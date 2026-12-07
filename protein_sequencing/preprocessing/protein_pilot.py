"""Preprocessing of ProteinPilot peptide summaries (one .xlsx export per sample)."""

from dataclasses import dataclass
from pathlib import Path

from python_calamine import CalamineWorkbook

from protein_sequencing.preprocessing.core import PeptideObservation, build_result
from protein_sequencing.preprocessing.groups import SampleGroups
from protein_sequencing.preprocessing.result import PreprocessingResult
from protein_sequencing.protein import Protein, protein_accession


@dataclass(frozen=True)
class ProteinPilotSettings:
    """`fdr_threshold` selects the confidence cut-off from the FDR table: the first confidence threshold whose
    (global or local) FDR exceeds it. The table gives it as a fraction, the peptides' confidences are in percent.
    Cleavages are derived from the termini of the peptides, like for the other search engines. With `protein_modifications_only`, only the modifications ProteinPilot lists
    as protein modifications are used, otherwise all modifications of the peptide."""

    fdr_threshold: float = 0.1
    global_fdr: bool = True
    protein_modifications_only: bool = False


FDR_SHEET = "Distinct Peptide Level Data"
PEPTIDE_SHEET = "Peptide Summary"


def preprocess_protein_pilot(
    input_dir: str | Path,
    protein: Protein,
    sample_groups: SampleGroups | None = None,
    settings: ProteinPilotSettings = ProteinPilotSettings(),
) -> PreprocessingResult:
    """Collect the sites of a protein from all ProteinPilot .xlsx exports in a directory, one sample per file."""
    observations = []
    samples = []
    for file in sorted(Path(input_dir).glob("*.xlsx")):
        sample = file.name
        if sample_groups is not None:
            sample = sample_groups.sample_of(sample)
        file_observations = list(_read_file(file, sample, protein, settings))
        if file_observations:
            samples.append(sample)
            observations.extend(file_observations)
    if not samples:
        raise ValueError(
            "No matching isoform IDs found between the ProteinPilot exports and the fasta file."
        )

    groups = None
    if sample_groups is not None:
        groups = {sample: sample_groups.group_of(sample) for sample in samples}
    return build_result(protein, observations, samples, groups)


def _read_file(
    file: Path, sample: str, protein: Protein, settings: ProteinPilotSettings
):
    workbook = CalamineWorkbook.from_path(str(file))
    confidence_threshold = _confidence_threshold(
        workbook.get_sheet_by_name(FDR_SHEET).to_python(), settings
    )
    rows = workbook.get_sheet_by_name(PEPTIDE_SHEET).to_python()
    header_index = next(
        i
        for i, row in enumerate(rows)
        if "Conf" in row and "ProteinModifications" in row
    )
    header = rows[header_index]
    column = {name: header.index(name) for name in header if name}
    modifications_column = column[
        (
            "ProteinModifications"
            if settings.protein_modifications_only
            else "Modifications"
        )
    ]
    for row in rows[header_index + 1 :]:
        # ProteinPilot reports confidences in percent
        if not _number(row[column["Conf"]]) > confidence_threshold * 100:
            continue
        if not _belongs_to_protein(str(row[column["Accessions"]]), protein):
            continue
        peptide = str(row[column["Sequence"]])
        yield PeptideObservation(
            sample=sample,
            peptide=peptide,
            modifications=tuple(
                parse_modifications(str(row[modifications_column] or ""))
            ),
        )


def _confidence_threshold(rows: list[list], settings: ProteinPilotSettings) -> float:
    fdr_name = "Fit Global FDR" if settings.global_fdr else "Fit Local FDR"
    threshold_name = "Fit Confidence Threshold"
    for i, row in enumerate(rows):
        if threshold_name in row and fdr_name in row:
            threshold_index, fdr_index = row.index(threshold_name), row.index(fdr_name)
            for value_row in rows[i + 1 :]:
                if _number(value_row[fdr_index]) > settings.fdr_threshold:
                    return _number(value_row[threshold_index])
    raise ValueError(
        "No confidence threshold found in the FDR table of the ProteinPilot export."
    )


def _belongs_to_protein(accessions: str, protein: Protein) -> bool:
    return any(
        protein_accession(accession) == protein.accession
        for accession in accessions.split(";")
    )


def parse_modifications(modifications: str) -> list[tuple[str, int]]:
    """Modifications like "Phospho(S)@5; Oxidation(M)@2; Acetyl@N-term" as (type, residue) pairs.

    Modifications of the termini are left out, as they are not modifications of a residue.
    """
    result = []
    for modification in modifications.split(";"):
        modification = modification.strip()
        if "@" not in modification:
            continue
        name, _, position = modification.rpartition("@")
        if not position.strip().isdigit():
            continue
        result.append((name.split("(")[0].strip(), int(position)))
    return result


def _number(value) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")
