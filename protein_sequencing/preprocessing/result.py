"""The outcome of preprocessing: which modification and cleavage sites were detected in which sample."""

import csv
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from protein_sequencing.protein import Segment, SequencePosition

# Number of rows in the result CSV files that describe the sites before the per-sample rows start
CSV_HEADER_ROWS = 3
CLEAVAGE_TYPE = "Non-Tryptic"


@dataclass(frozen=True)
class ModificationSite:
    """A modification of a residue, e.g. a phosphorylation of S8."""

    modification: str
    amino_acid: str
    position: SequencePosition

    @property
    def label(self) -> str:
        """The label the plots show, e.g. S8."""
        return f"{self.amino_acid}{self.position.position}"

    @property
    def id(self) -> str:
        """Unique identifier used in the result files, e.g. Phospho(S)@8_general."""
        return f"{self.modification}({self.amino_acid})@{self.position.position}_{self.position.segment.value}"


@dataclass(frozen=True)
class CleavageSite:
    """A run of neighbouring cleavage sites, each numbered by the residue before the cut (P1)."""

    start: int
    end: int
    segment: Segment = Segment.GENERAL

    @property
    def label(self) -> str:
        """The label the plots show, e.g. 14 or 7-9."""
        return str(self.start) if self.start == self.end else f"{self.start}-{self.end}"

    @property
    def id(self) -> str:
        return f"{self.label}_{self.segment.value}"

    @property
    def first(self) -> SequencePosition:
        return SequencePosition(self.start, self.segment)

    @property
    def last(self) -> SequencePosition:
        return SequencePosition(self.end, self.segment)

    @property
    def positions(self) -> list[SequencePosition]:
        return [
            SequencePosition(position, self.segment)
            for position in range(self.start, self.end + 1)
        ]


@dataclass
class PreprocessingResult:
    """Detected sites per sample.

    `sample_groups` holds the group of every sample in which the protein was measured, in a stable order (the group
    is missing if no metadata was given). `modifications` holds whether a site was detected in a sample, `cleavages`
    the fraction of the cleavage positions of a site that were detected in a sample. Both are indexed by sample and
    have one column per site, in the order in which the sites are drawn along the sequence.
    """

    sample_groups: pd.Series
    modifications: pd.DataFrame
    cleavages: pd.DataFrame

    @property
    def modification_sites(self) -> list[ModificationSite]:
        return list(self.modifications.columns)

    @property
    def cleavage_sites(self) -> list[CleavageSite]:
        return list(self.cleavages.columns)

    @property
    def groups(self) -> list[str]:
        """The groups that have at least one sample, in order of their first sample."""
        return list(dict.fromkeys(self.sample_groups.dropna()))

    def write_csv(self, prefix: str | Path) -> tuple[Path, Path]:
        """Write the result as `<prefix>_mods.csv` and `<prefix>_cleavages.csv` and return both paths."""
        mods_file = Path(f"{prefix}_mods.csv")
        cleavages_file = Path(f"{prefix}_cleavages.csv")
        mods_file.parent.mkdir(parents=True, exist_ok=True)
        sites = self.modification_sites
        _write_table(
            mods_file,
            ids=[site.id for site in sites],
            header_rows=[
                [site.modification for site in sites],
                [site.label for site in sites],
                [site.position.segment.value for site in sites],
            ],
            sample_groups=self.sample_groups,
            values=self.modifications.astype(int),
        )
        cleavages = self.cleavage_sites
        _write_table(
            cleavages_file,
            ids=[site.id for site in cleavages],
            header_rows=[
                [CLEAVAGE_TYPE for _ in cleavages],
                [site.label for site in cleavages],
                [site.segment.value for site in cleavages],
            ],
            sample_groups=self.sample_groups,
            values=self.cleavages,
        )
        return mods_file, cleavages_file

    @classmethod
    def read_csv(
        cls, mods_file: str | Path, cleavages_file: str | Path
    ) -> "PreprocessingResult":
        """Read a result written by write_csv."""
        mods_groups, mods_header, mods_values = _read_table(mods_file)
        modification_sites = [
            ModificationSite(
                modification,
                label[0],
                SequencePosition(int(label[1:]), Segment(segment)),
            )
            for modification, label, segment in mods_header
        ]
        cleavage_groups, cleavage_header, cleavage_values = _read_table(cleavages_file)
        cleavage_sites = [
            _parse_cleavage_label(label, Segment(segment))
            for _, label, segment in cleavage_header
        ]
        sample_groups = pd.concat([mods_groups, cleavage_groups])
        sample_groups = sample_groups[~sample_groups.index.duplicated()]
        modifications = mods_values.astype(int).astype(bool)
        modifications.columns = modification_sites
        cleavages = cleavage_values.astype(float)
        cleavages.columns = cleavage_sites
        return cls(
            sample_groups,
            modifications.reindex(sample_groups.index, fill_value=False),
            cleavages.reindex(sample_groups.index, fill_value=0.0),
        )


def _write_table(
    file: Path,
    ids: list[str],
    header_rows: list[list[str]],
    sample_groups: pd.Series,
    values: pd.DataFrame,
) -> None:
    with open(file, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["ID", "Group", *ids])
        for row in header_rows:
            writer.writerow(["", "", *row])
        for sample, group in sample_groups.items():
            group = "" if pd.isna(group) else group
            writer.writerow([sample, group, *values.loc[sample].tolist()])


def _read_table(
    file: str | Path,
) -> tuple[pd.Series, list[tuple[str, ...]], pd.DataFrame]:
    df = pd.read_csv(file, dtype=str, keep_default_na=False)
    site_columns = [column for column in df.columns if column not in ("ID", "Group")]
    # One (type, label, segment) triple per site
    header = [tuple(df[column].iloc[:CSV_HEADER_ROWS]) for column in site_columns]
    samples = df.iloc[CSV_HEADER_ROWS:]
    sample_groups = pd.Series(
        samples["Group"].replace("", None).values,
        index=samples["ID"].values,
        dtype=object,
    )
    values = samples[site_columns].set_axis(samples["ID"].values)
    return sample_groups, header, values


def _parse_cleavage_label(label: str, segment: Segment) -> CleavageSite:
    start, _, end = label.partition("-")
    return CleavageSite(int(start), int(end or start), segment)
