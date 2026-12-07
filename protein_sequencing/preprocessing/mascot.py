"""Preprocessing of Mascot CSV exports (one file per sample). Mascot exports only yield modifications."""

import csv
import re
from pathlib import Path

from protein_sequencing.preprocessing.core import PeptideObservation, build_result
from protein_sequencing.preprocessing.groups import SampleGroups
from protein_sequencing.preprocessing.result import PreprocessingResult
from protein_sequencing.protein import Protein, protein_accession

_SECTION_SEPARATOR = "-" * 40
# Mascot sometimes interrupts a table row with a cache warning, which splits the row over two lines
_CACHE_WARNING = re.compile(
    r"Protein: \w{6,} has \d+ cached-but \d+ from the re-load\w*"
)


def preprocess_mascot(
    input_dir: str | Path, protein: Protein, sample_groups: SampleGroups | None = None
) -> PreprocessingResult:
    """Collect the modification sites of a protein from all Mascot CSV exports in a directory."""
    observations = []
    samples = []
    for file in sorted(path for path in Path(input_dir).iterdir() if path.is_file()):
        sample = file.name
        if sample_groups is not None:
            sample = sample_groups.sample_of(sample)
        file_observations = list(_read_file(file, sample, protein))
        if file_observations:
            samples.append(sample)
            observations.extend(file_observations)
    if not samples:
        raise ValueError(
            "No matching isoform IDs found between the Mascot exports and the fasta file."
        )

    groups = None
    if sample_groups is not None:
        groups = {sample: sample_groups.group_of(sample) for sample in samples}
    return build_result(protein, observations, samples, groups)


def _read_file(file: Path, sample: str, protein: Protein):
    lines = file.read_text(encoding="utf-8").splitlines()
    variable_modifications = _variable_modifications(lines)
    for row in _protein_hits(lines):
        if protein_accession(row["prot_acc"]) != protein.accession:
            continue
        yield PeptideObservation(
            sample=sample,
            peptide=row["pep_seq"],
            modifications=tuple(
                parse_modification_positions(
                    row["pep_var_mod_pos"], variable_modifications
                )
            ),
            # The original Mascot preprocessing never derived cleavages
            use_for_cleavages=False,
        )


def _section(lines: list[str], title: str) -> list[str]:
    """The lines of a section, from the line after its title to the next separator line."""
    start = next(
        (i for i, line in enumerate(lines) if line.startswith(f'"{title}')), None
    )
    if start is None:
        return []
    section = []
    for line in lines[start + 1 :]:
        if line.startswith(_SECTION_SEPARATOR):
            break
        section.append(line)
    return section


def _variable_modifications(lines: list[str]) -> dict[int, str]:
    """The variable modifications by their identifier, e.g. {1: "Phospho"} for 1,"Phospho (ST)",79.966331."""
    modifications = {}
    for row in csv.reader(_section(lines, "Variable modifications")):
        if len(row) >= 2 and row[0].strip().isdigit():
            modifications[int(row[0])] = row[1].split(" ")[0]
    return modifications


def _protein_hits(lines: list[str]) -> list[dict[str, str]]:
    section = _section(lines, "Protein hits")
    header_index = next(
        (i for i, line in enumerate(section) if line.startswith("prot_hit_num")), None
    )
    if header_index is None:
        return []
    header = next(csv.reader([section[header_index]]))
    rows = []
    data_lines = iter(section[header_index + 1 :])
    for line in data_lines:
        if not line.strip():
            continue
        if _CACHE_WARNING.search(line):
            line = _CACHE_WARNING.sub("", line).strip() + next(data_lines, "")
        row = next(csv.reader([line]))
        if len(row) != len(header):
            continue
        rows.append(dict(zip(header, row)))
    return rows


def parse_modification_positions(
    positions: str, variable_modifications: dict[int, str]
) -> list[tuple[str, int]]:
    """Modifications of a pep_var_mod_pos string like "0.0010000.0" as (type, residue) pairs.

    The digits between the dots hold the identifier of the modification of every residue (0 for none); the digits
    before and after them stand for the termini and are left out.
    """
    parts = positions.strip("\"'").split(".")
    if len(parts) != 3:
        return []
    return [
        (variable_modifications[int(digit)], residue)
        for residue, digit in enumerate(parts[1], start=1)
        if digit != "0" and int(digit) in variable_modifications
    ]
