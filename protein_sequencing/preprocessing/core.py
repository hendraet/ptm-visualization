"""Turns the peptides identified in the samples into the modification and cleavage sites of a protein.

The parsers for the different search engines (MaxQuant, MSFragger, ...) only extract `PeptideObservation`s. Everything
else happens here, the same way for all of them: the peptides are located in the isoforms of the protein, their
modifications and non-tryptic termini are translated into the reference coordinates of the protein, and the sites
are collected per sample.
"""

from collections import defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field

import pandas as pd

from protein_sequencing.preprocessing.result import (
    CleavageSite,
    ModificationSite,
    PreprocessingResult,
)
from protein_sequencing.protein import Protein, SequencePosition

# Trypsin cleaves after these residues, so a peptide terminus next to them is not a sign of a different protease
TRYPTIC_RESIDUES = frozenset("KR")


@dataclass(frozen=True)
class PeptideObservation:
    """A peptide identified in a sample.

    `modifications` holds (modification type, residue) pairs with the residue counted from 1 within the peptide.
    `use_for_modifications` and `use_for_cleavages` allow a parser to use a peptide only for one kind of site, e.g.
    to only take modifications from confident identifications.
    """

    sample: str
    peptide: str
    modifications: tuple[tuple[str, int], ...] = field(default=())
    use_for_modifications: bool = True
    use_for_cleavages: bool = True


def normalize_modification(modification: str, amino_acid: str) -> str:
    """Deamidation of arginine is citrullination, so it is reported as such."""
    if modification == "Deamidated" and amino_acid == "R":
        return "Citrullination"
    return modification


def build_result(
    protein: Protein,
    observations: Iterable[PeptideObservation],
    samples: Iterable[str],
    sample_groups: Mapping[str, str] | None = None,
) -> PreprocessingResult:
    """Collect the sites of all observations per sample.

    `samples` are all samples in which the protein was measured, including the ones without any detected site, so
    that frequencies are relative to all of them. Peptides that do not occur in any isoform are skipped.
    """
    samples = list(dict.fromkeys(samples))
    modifications_per_sample: dict[str, set[ModificationSite]] = defaultdict(set)
    cleavages_per_sample: dict[str, set[SequencePosition]] = defaultdict(set)

    for observation in observations:
        match = protein.find_peptide(observation.peptide)
        if match is None:
            continue
        isoform, start = match
        if observation.use_for_modifications:
            modifications_per_sample[observation.sample].update(
                _modification_sites(protein, observation, isoform, start)
            )
        if observation.use_for_cleavages:
            cleavages_per_sample[observation.sample].update(
                _cleavage_positions(protein, observation.peptide, isoform, start)
            )

    unknown_samples = (set(modifications_per_sample) | set(cleavages_per_sample)) - set(
        samples
    )
    if unknown_samples:
        raise ValueError(
            f"Peptides were observed in samples that are not listed as measured: {sorted(unknown_samples)}"
        )

    modification_sites = sorted(
        set().union(*modifications_per_sample.values()),
        key=lambda site: (protein.order_key(site.position), site.modification),
    )
    modifications = pd.DataFrame(
        [
            [site in modifications_per_sample[sample] for site in modification_sites]
            for sample in samples
        ],
        index=pd.Index(samples, dtype=object),
        columns=pd.Index(modification_sites, dtype=object),
        dtype=bool,
    )

    cleavage_sites = merge_cleavage_positions(
        set().union(*cleavages_per_sample.values()), protein
    )
    cleavages = pd.DataFrame(
        [
            [
                _fraction_detected(site, cleavages_per_sample[sample])
                for site in cleavage_sites
            ]
            for sample in samples
        ],
        index=pd.Index(samples, dtype=object),
        columns=pd.Index(cleavage_sites, dtype=object),
        dtype=float,
    )

    groups = pd.Series(
        [
            None if sample_groups is None else sample_groups.get(sample)
            for sample in samples
        ],
        index=pd.Index(samples, dtype=object),
        dtype=object,
    )
    return PreprocessingResult(groups, modifications, cleavages)


def _modification_sites(
    protein: Protein, observation: PeptideObservation, isoform, start: int
) -> list[ModificationSite]:
    sites = []
    for modification, residue in observation.modifications:
        # Residue 0 is the peptide's N-terminus, which isn't a site on the protein
        if not 1 <= residue <= len(observation.peptide):
            continue
        amino_acid = observation.peptide[residue - 1]
        sites.append(
            ModificationSite(
                normalize_modification(modification, amino_acid),
                amino_acid,
                protein.locate(isoform, start + residue - 1),
            )
        )
    return sites


def _cleavage_positions(
    protein: Protein, peptide: str, isoform, start: int
) -> list[SequencePosition]:
    """Positions of the non-tryptic cuts that produced the peptide, each numbered by the residue before the cut.

    The termini of the protein itself are not cuts.
    """
    positions = []
    before_n_terminus = start - 1
    if (
        before_n_terminus >= 0
        and isoform.sequence[before_n_terminus] not in TRYPTIC_RESIDUES
    ):
        positions.append(protein.locate(isoform, before_n_terminus))
    c_terminus = start + len(peptide) - 1
    if c_terminus < len(isoform) - 1 and peptide[-1] not in TRYPTIC_RESIDUES:
        positions.append(protein.locate(isoform, c_terminus))
    return positions


def merge_cleavage_positions(
    positions: Iterable[SequencePosition], protein: Protein
) -> list[CleavageSite]:
    """Merge neighbouring cleavage positions of the same segment into ranges, in drawing order."""
    # Positions before and after an alternative exon are never consecutive numbers, so a run can't span the exon
    sites: list[CleavageSite] = []
    for position in sorted(positions, key=protein.order_key):
        last = sites[-1] if sites else None
        if (
            last is not None
            and last.segment == position.segment
            and last.end + 1 == position.position
        ):
            sites[-1] = CleavageSite(last.start, position.position, last.segment)
        else:
            sites.append(
                CleavageSite(position.position, position.position, position.segment)
            )
    return sites


def _fraction_detected(site: CleavageSite, detected: set[SequencePosition]) -> float:
    positions = site.positions
    return sum(position in detected for position in positions) / len(positions)
