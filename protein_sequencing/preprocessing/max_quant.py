"""Preprocessing of MaxQuant evidence tables."""

from collections.abc import Iterator

import pandas as pd

from protein_sequencing.preprocessing.core import PeptideObservation, build_result
from protein_sequencing.preprocessing.result import PreprocessingResult
from protein_sequencing.protein import Protein, protein_accession

DEFAULT_PEP_THRESHOLD = 0.01

# Abbreviations MaxQuant uses in modified sequences for common modifications
_ABBREVIATIONS = {
    "ph": "Phospho",
    "ac": "Acetyl",
    "gg": "GG",
    "me": "Methyl",
    "ci": "Citrullination",
    "de": "Deamidated",
    "ox": "Oxidation",
}
_TERMINAL_SITES = ("Protein N-term", "Protein C-term")


def preprocess_max_quant(
    evidence_df: pd.DataFrame,
    protein: Protein,
    pep_threshold: float = DEFAULT_PEP_THRESHOLD,
    metadata_df: pd.DataFrame | None = None,
    metadata_column: str | None = None,
) -> PreprocessingResult:
    """Collect the modification and cleavage sites of a protein from a MaxQuant evidence table.

    The table needs the columns Sequence, Modified sequence, Protein ID, Sample and PEP. Modifications are only taken
    from identifications with a PEP below the threshold, cleavages from all identifications. If metadata is given,
    every sample has to be listed in its Sample column and is assigned the group in `metadata_column`.
    """
    sample_groups = None
    if metadata_df is not None:
        sample_groups = _sample_groups(evidence_df, metadata_df, metadata_column)

    protein_ids = evidence_df["Protein ID"].fillna("").astype(str)
    belongs_to_protein = protein_ids.map(
        lambda ids: any(
            protein_accession(protein_id) == protein.accession
            for protein_id in ids.split(";")
        )
    )
    protein_evidence = evidence_df[belongs_to_protein]
    if protein_evidence.empty:
        raise ValueError(
            "No matching isoform IDs found between the uploaded evidence file and the fasta file."
        )

    return build_result(
        protein,
        _observations(protein_evidence, pep_threshold),
        samples=protein_evidence["Sample"].astype(str),
        sample_groups=sample_groups,
    )


def _sample_groups(
    evidence_df: pd.DataFrame, metadata_df: pd.DataFrame, metadata_column: str | None
) -> dict[str, str]:
    if metadata_column not in metadata_df.columns:
        raise ValueError(
            f"Metadata column '{metadata_column}' not found in metadata DataFrame columns: {metadata_df.columns}"
        )
    metadata = metadata_df[["Sample", metadata_column]].dropna()
    groups = dict(
        zip(metadata["Sample"].astype(str), metadata[metadata_column].astype(str))
    )
    missing_samples = set(evidence_df["Sample"].astype(str)) - set(groups)
    if missing_samples:
        raise ValueError(
            f"The following samples from the evidence file are missing in the metadata file: {missing_samples}"
        )
    return groups


def _observations(
    evidence_df: pd.DataFrame, pep_threshold: float
) -> Iterator[PeptideObservation]:
    for sample, peptide, modified_peptide, pep in zip(
        evidence_df["Sample"].astype(str),
        evidence_df["Sequence"],
        evidence_df["Modified sequence"],
        evidence_df["PEP"],
    ):
        yield PeptideObservation(
            sample=sample,
            peptide=peptide,
            modifications=tuple(parse_modified_sequence(modified_peptide)),
            # NaN compares as False, so identifications without PEP are not confident
            use_for_modifications=bool(float(pep) < pep_threshold),
        )


def parse_modified_sequence(modified_sequence: str) -> list[tuple[str, int]]:
    """The modifications of a MaxQuant modified sequence as (type, residue) pairs.

    Residues are counted from 1 within the peptide; 0 stands for the peptide's N-terminus. For example,
    "_AS(Phospho (STY))M(ox)K_" yields [("Phospho", 2), ("Oxidation", 3)]. Modifications of the protein termini are
    left out.
    """
    modifications = []
    residue = 0
    position = 0
    sequence = str(modified_sequence).strip("_")
    while position < len(sequence):
        char = sequence[position]
        if char == "(":
            end = _closing_parenthesis(sequence, position)
            annotation = sequence[position + 1 : end]
            modification = _modification_type(annotation)
            if modification is not None:
                modifications.append((modification, residue))
            position = end + 1
            continue
        if char.isalpha():
            residue += 1
        position += 1
    return modifications


def _closing_parenthesis(sequence: str, opening: int) -> int:
    depth = 0
    for position in range(opening, len(sequence)):
        if sequence[position] == "(":
            depth += 1
        elif sequence[position] == ")":
            depth -= 1
            if depth == 0:
                return position
    raise ValueError(f"Unbalanced parentheses in modified sequence '{sequence}'")


def _modification_type(annotation: str) -> str | None:
    """Turn an annotation like "Phospho (STY)" or "ph" into the modification type, or None for terminal ones."""
    name, _, site = annotation.partition(" (")
    if site.rstrip(")") in _TERMINAL_SITES:
        return None
    return _ABBREVIATIONS.get(name, name)
