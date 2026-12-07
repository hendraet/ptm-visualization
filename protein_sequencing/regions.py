"""Regions of a protein, e.g. domains, that the plots draw as boxes along the sequence."""

import csv
from dataclasses import dataclass
from pathlib import Path

from protein_sequencing.protein import Protein, Segment, SequencePosition

REGIONS_CSV_COLUMNS = ("name", "region_end", "group", "short_name")


@dataclass(frozen=True)
class Region:
    """A region ending at `end` (inclusive). It starts after the region before it.

    `group` selects the fill colour of the region, `short_name` is shown where the full name would not fit.
    The two variants of an alternative exon are two regions that both start after the region before the exon; the
    end of the second one is given in its own numbering (see protein.SequencePosition).
    """

    name: str
    end: int
    group: str = "A"
    short_name: str = ""


@dataclass(frozen=True)
class RegionSpan:
    """A region together with the reference positions it covers (inclusive) and the segment it belongs to."""

    region: Region
    start: int
    end: int
    segment: Segment = Segment.GENERAL

    def __contains__(self, position: SequencePosition) -> bool:
        if position.segment != self.segment:
            return False
        return self.start <= position.position <= self.end

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def read_regions_csv(regions_file: str | Path) -> list[Region]:
    """Read regions from a CSV file with the columns name, region_end, group and short_name."""
    with open(regions_file, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        if not set(reader.fieldnames or ()) >= set(REGIONS_CSV_COLUMNS):
            raise ValueError(
                "Regions file must contain at least the columns 'name', 'region_end', 'group' and 'short_name' but "
                f"got {reader.fieldnames}"
            )
        regions = []
        for line_number, row in enumerate(reader, start=2):
            try:
                end = int(row["region_end"])
            except (TypeError, ValueError):
                raise ValueError(
                    f"Line {line_number} of the regions file has no valid region_end: '{row['region_end']}'"
                )
            regions.append(
                Region(row["name"], end, row["group"], row["short_name"] or "")
            )
    if not regions:
        raise ValueError("The regions file does not contain any regions.")
    return regions


def region_spans(regions: list[Region], protein: Protein) -> list[RegionSpan]:
    """Check that the regions cover the protein exactly and return the positions each of them covers.

    Raises a ValueError with an explanation if the regions do not match the protein.
    """
    if not regions:
        raise ValueError("At least one region is required.")
    _check_total_length(regions, protein)
    if protein.exon is None:
        return _spans_without_exon(regions)
    return _spans_with_exon(regions, protein)


def _check_total_length(regions: list[Region], protein: Protein) -> None:
    last_region_end = max(region.end for region in regions)
    if last_region_end != protein.length:
        raise ValueError(
            f"The longest original sequence has a length of {protein.length}, but the regions file only contains "
            f"regions up to position {last_region_end}. Please adjust the regions in the corresponding CSV file to "
            "match the sequence length."
        )


def _spans_without_exon(regions: list[Region]) -> list[RegionSpan]:
    spans = []
    start = 1
    for region in regions:
        if region.end < start:
            raise ValueError(
                f"Region '{region.name}' ends at {region.end}, which is not after the end of the region before it "
                f"({start - 1}). Region ends have to increase."
            )
        spans.append(RegionSpan(region, start, region.end))
        start = region.end + 1
    return spans


def _spans_with_exon(regions: list[Region], protein: Protein) -> list[RegionSpan]:
    exon = protein.exon
    ends = [region.end for region in regions]
    if exon.start == 0:
        first_exon_region = 0
    elif exon.start in ends:
        first_exon_region = ends.index(exon.start) + 1
    else:
        raise ValueError(
            f"Exon start {exon.start} does not match any region end, please check your supplied region list - "
            "maybe it is missing some regions or it doesn't match the provided fasta sequence."
        )
    if first_exon_region + 2 > len(regions):
        raise ValueError(
            f"Exon start {exon.start} matches a region end, but there are not enough regions after it for both "
            "variants of the alternative exon, please check your supplied region list."
        )

    region_1, region_2 = regions[first_exon_region : first_exon_region + 2]
    lengths = (region_1.end - exon.start, region_2.end - exon.start)
    if lengths == (exon.exon_2.length, exon.exon_1.length) and lengths != (
        exon.exon_1.length,
        exon.exon_2.length,
    ):
        # The regions list the variants the other way round than the alignment
        region_1, region_2 = region_2, region_1
    for region, variant in ((region_1, exon.exon_1), (region_2, exon.exon_2)):
        if region.end - exon.start != variant.length:
            raise ValueError(
                f"The alternative exon of the isoform(s) {', '.join(variant.isoforms)} has a length of "
                f"{variant.length}, so a region ending at {exon.start + variant.length} is expected right after "
                f"the region ending at {exon.start}, but got region '{region.name}' ending at {region.end}."
            )

    spans = _spans_without_exon(regions[:first_exon_region])
    spans.append(RegionSpan(region_1, exon.start + 1, region_1.end, Segment.EXON_1))
    spans.append(RegionSpan(region_2, exon.start + 1, region_2.end, Segment.EXON_2))
    start = exon.end + 1
    for region in regions[first_exon_region + 2 :]:
        if region.end < start:
            raise ValueError(
                f"Region '{region.name}' ends at {region.end}, which is not after the end of the alternative exon "
                f"({start - 1}). Region ends have to increase."
            )
        spans.append(RegionSpan(region, start, region.end))
        start = region.end + 1
    return spans


def span_of(spans: list[RegionSpan], position: SequencePosition) -> RegionSpan:
    """The region span a position lies in."""
    for span in spans:
        if position in span:
            return span
    raise ValueError(f"Position {position} lies outside of all regions.")
