"""Reading the sample groups of the file based preprocessors (Mascot, MSFragger, ProteinPilot)."""

from dataclasses import dataclass
from pathlib import Path

import pandas as pd


@dataclass(frozen=True)
class SampleGroups:
    """The group of every sample, and which input files are replicates that are merged into another sample."""

    groups: dict[str, str]
    replicate_of: dict[str, str]

    def sample_of(self, name: str) -> str:
        return self.replicate_of.get(name, name)

    def group_of(self, sample: str) -> str:
        if sample not in self.groups:
            raise ValueError(f"Sample '{sample}' is not listed in the groups file.")
        return self.groups[sample]


def read_groups_csv(groups_file: str | Path) -> SampleGroups:
    """Read a groups CSV with the columns file_name and group_name, and optionally replicate.

    A file named in the replicate column of a row is merged into the sample of that row.
    """
    df = pd.read_csv(groups_file, dtype=str)
    missing = {"file_name", "group_name"} - set(df.columns)
    if missing:
        raise ValueError(f"The groups file is missing the column(s) {sorted(missing)}.")
    groups = dict(zip(df["file_name"], df["group_name"]))
    replicate_of = {}
    if "replicate" in df.columns:
        replicate_of = {
            replicate: sample
            for sample, replicate in zip(df["file_name"], df["replicate"])
            if pd.notna(replicate)
        }
    return SampleGroups(groups, replicate_of)
