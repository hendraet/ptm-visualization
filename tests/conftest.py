from dataclasses import dataclass
from functools import cache
from pathlib import Path

import pandas as pd
import pytest

from protein_sequencing.plotting.style import ModificationStyle, PlotStyle, Side
from protein_sequencing.preprocessing import PreprocessingResult, preprocess_max_quant
from protein_sequencing.protein import Protein
from protein_sequencing.regions import RegionSpan, read_regions_csv, region_spans

TEST_DATA = Path(__file__).parent / "test_data"
GFAP_DIR = TEST_DATA / "GFAP_P14136"
GFAP_EXTENDED_DIR = TEST_DATA / "GFAP_P14136_extended"
TAU_DIR = TEST_DATA / "TAU_P10636"
SATB1_DIR = TEST_DATA / "SATB1_Q01826"


@dataclass(frozen=True)
class Dataset:
    fasta: Path
    evidence: Path
    metadata: Path
    regions: Path
    # Directory with the expected results, if any
    expected: Path | None = None

    def evidence_df(self) -> pd.DataFrame:
        return pd.read_csv(self.evidence, sep="\t")

    def metadata_df(self) -> pd.DataFrame:
        return pd.read_csv(self.metadata)


DATASETS = {
    "gfap": Dataset(
        GFAP_DIR / "uniprotkb_P14136.fasta",
        GFAP_DIR / "evidence_df.csv",
        GFAP_DIR / "metadata_df.csv",
        GFAP_DIR / "regions.csv",
        GFAP_DIR,
    ),
    "gfap_extended": Dataset(
        GFAP_DIR / "uniprotkb_P14136.fasta",
        GFAP_EXTENDED_DIR / "evidence_df.csv",
        GFAP_DIR / "metadata_df.csv",
        GFAP_DIR / "regions.csv",
        GFAP_EXTENDED_DIR,
    ),
    "tau_5_8": Dataset(
        TAU_DIR / "uniprotkb_P10636_5_8.fasta",
        TAU_DIR / "evidence_df.csv",
        TAU_DIR / "metadata_df.csv",
        TAU_DIR / "regions.csv",
        TAU_DIR,
    ),
    "tau_7_8": Dataset(
        TAU_DIR / "uniprotkb_P10636_7_8.fasta",
        TAU_DIR / "evidence_df.csv",
        TAU_DIR / "metadata_df.csv",
        TAU_DIR / "regions.csv",
    ),
    "satb1": Dataset(
        SATB1_DIR / "Q01826_SATB1.fasta",
        SATB1_DIR / "evidence_df.csv",
        SATB1_DIR / "metadata_df.csv",
        SATB1_DIR / "regions.csv",
        SATB1_DIR,
    ),
}


# Aligning and preprocessing take a while, so every dataset is only processed once. The returned objects are
# immutable (Protein, spans) or must not be changed by the tests (results).
@cache
def protein(name: str) -> Protein:
    return Protein.from_fasta(DATASETS[name].fasta)


@cache
def spans(name: str) -> tuple[RegionSpan, ...]:
    return tuple(region_spans(read_regions_csv(DATASETS[name].regions), protein(name)))


@cache
def result(name: str, with_groups: bool = True) -> PreprocessingResult:
    dataset = DATASETS[name]
    return preprocess_max_quant(
        dataset.evidence_df(),
        protein(name),
        pep_threshold=0.01,
        metadata_df=dataset.metadata_df() if with_groups else None,
        metadata_column="Group" if with_groups else None,
    )


MODIFICATIONS = {
    "Phospho": ModificationStyle("Phosphorylation", "#000000", ("S", "T", "Y"), Side.A),
    "Acetyl": ModificationStyle("Acetylation", "#93478F", ("K",), Side.B),
    "GG": ModificationStyle("Ubiquitination", "#548056", ("K",), Side.B),
    "GlyGly": ModificationStyle("Ubiquitination", "#548056", ("K",), Side.B),
    "Citrullination": ModificationStyle("Citrullination", "#4682B4", ("R",), Side.B),
    "Deamidated": ModificationStyle("Deamidation", "#34AEEB", ("N", "Q", "R"), Side.A),
}


@pytest.fixture
def style() -> PlotStyle:
    return PlotStyle(MODIFICATIONS, length=1134, depth=567, font_size=12)
