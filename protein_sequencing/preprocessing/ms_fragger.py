"""Preprocessing of MSFragger (FragPipe) combined_modified_peptide.tsv files."""

import re
from collections.abc import Mapping
from pathlib import Path

import pandas as pd

from protein_sequencing.preprocessing.core import PeptideObservation, build_result
from protein_sequencing.preprocessing.groups import SampleGroups
from protein_sequencing.preprocessing.result import PreprocessingResult
from protein_sequencing.protein import Protein, protein_accession

# Mass shifts (as written in the modified sequence) of the modifications that are reported
DEFAULT_MODIFICATION_MASSES = {
    "42.0106": "Acetyl",
    "79.9663": "Phospho",
    "114.0429": "GG",
    "14.0157": "Methyl",
    "0.9840": "Citrullination",
}
_INTENSITY_SUFFIX = " Intensity"
_MASS_SHIFT = re.compile(r"\[([^\]]*)\]")


def preprocess_ms_fragger(
    peptide_file: str | Path,
    protein: Protein,
    sample_groups: SampleGroups | None = None,
    modification_masses: Mapping[str, str] = DEFAULT_MODIFICATION_MASSES,
    accession_aliases: Mapping[str, str] | None = None,
) -> PreprocessingResult:
    """Collect the sites of a protein from a FragPipe combined_modified_peptide.tsv.

    Every "<sample> Intensity" column (except MaxLFQ intensities) is a sample, and a peptide counts as observed in it
    if its intensity is above 0. `accession_aliases` maps protein IDs of the file to accessions of the FASTA file.
    """
    df = pd.read_csv(peptide_file, sep="\t")
    accession_aliases = accession_aliases or {}
    intensity_columns = [
        column
        for column in df.columns
        if column.endswith(_INTENSITY_SUFFIX) and "MaxLFQ" not in column
    ]
    accessions = df["Protein ID"].astype(str).map(lambda a: accession_aliases.get(a, a))
    df = df[accessions.map(protein_accession) == protein.accession]
    if df.empty:
        raise ValueError(
            "No matching isoform IDs found between the uploaded peptide file and the fasta file."
        )

    observations = []
    measured_samples = []
    for column in intensity_columns:
        sample = column.removesuffix(_INTENSITY_SUFFIX).strip()
        if sample_groups is not None:
            sample = sample_groups.sample_of(sample)
        observed = df[pd.to_numeric(df[column], errors="coerce").fillna(0) > 0]
        if observed.empty:
            continue
        measured_samples.append(sample)
        for peptide, modified_peptide in zip(
            observed["Peptide Sequence"], observed["Modified Sequence"]
        ):
            observations.append(
                PeptideObservation(
                    sample=sample,
                    peptide=peptide,
                    modifications=tuple(
                        parse_modified_sequence(modified_peptide, modification_masses)
                    ),
                )
            )

    groups = None
    if sample_groups is not None:
        groups = {sample: sample_groups.group_of(sample) for sample in measured_samples}
    return build_result(protein, observations, measured_samples, groups)


def parse_modified_sequence(
    modified_sequence: str, modification_masses: Mapping[str, str]
) -> list[tuple[str, int]]:
    """The known modifications of a modified sequence like "n[42.0106]AS[79.9663]K" as (type, residue) pairs.

    Residues are counted from 1; a leading "n" stands for the N-terminus (residue 0) and a trailing "c" for the
    C-terminus. Mass shifts that are not in `modification_masses` are left out.
    """
    modifications = []
    residue = 0
    previous_token = ""
    for token in re.split(r"(\[[^\]]*\])", str(modified_sequence)):
        mass_shift = _MASS_SHIFT.fullmatch(token)
        if mass_shift:
            modification = modification_masses.get(mass_shift.group(1))
            # A shift after "c" belongs to the C-terminus, not to the last residue
            if modification is not None and not previous_token.endswith("c"):
                modifications.append((modification, residue))
            continue
        # Lower case "n" and "c" mark the termini and are not residues
        residue += sum(1 for char in token if char.isupper())
        previous_token = token
    return modifications
