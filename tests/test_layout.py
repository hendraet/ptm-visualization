"""Regions, the sequence track, label placement and text measurement."""

import itertools
import random

import pytest

from protein_sequencing.plotting.label_placement import (
    assign_line_levels,
    spread,
    stagger,
)
from protein_sequencing.plotting.sequence_track import SequenceTrack
from protein_sequencing.protein import Segment, SequencePosition
from protein_sequencing.regions import Region, read_regions_csv, region_spans, span_of
from protein_sequencing.text import measure, text_lines, text_width
from tests.conftest import GFAP_DIR, protein, spans
from tests.geometry import lines_cross

# Regions


def gfap_regions() -> list[Region]:
    return read_regions_csv(GFAP_DIR / "regions.csv")


def test_gfap_region_spans():
    gfap_spans = spans("gfap")
    alpha, epsilon = gfap_spans[-2:]
    assert (alpha.region.name, alpha.start, alpha.end, alpha.segment) == (
        "alpha",
        391,
        432,
        Segment.EXON_1,
    )
    assert (epsilon.region.name, epsilon.start, epsilon.end, epsilon.segment) == (
        "epsilon",
        391,
        431,
        Segment.EXON_2,
    )
    assert span_of(list(gfap_spans), SequencePosition(390)).region.name == "Pre-Exon"
    assert (
        span_of(list(gfap_spans), SequencePosition(431, Segment.EXON_2)).region.name
        == "epsilon"
    )


def test_exon_regions_in_either_order():
    regions = gfap_regions()
    swapped = regions[:-2] + [regions[-1], regions[-2]]
    by_segment = {
        span.segment: span.region.name
        for span in region_spans(swapped, protein("gfap"))
    }
    assert (
        by_segment[Segment.EXON_1] == "alpha"
        and by_segment[Segment.EXON_2] == "epsilon"
    )


@pytest.mark.parametrize(
    "regions, message",
    [
        # Too short
        (
            lambda r: r[:-3] + [Region("x", 390)],
            "The longest original sequence has a length of 432",
        ),
        # First exon missing
        (
            lambda r: r[:-2] + [r[-1]],
            "The longest original sequence has a length of 432",
        ),
        # The region before the exon does not end at its start
        (
            lambda r: r[:-4] + [Region("x", 380)] + r[-2:],
            "Exon start 390 does not match any region end",
        ),
        # Exon regions of the wrong length
        (lambda r: r[:-2] + [Region("a", 432), Region("e", 425)], "has a length of 41"),
        (lambda r: [r[1], r[0]] + r[2:], "Region ends have to increase"),
    ],
)
def test_invalid_regions(regions, message):
    with pytest.raises(ValueError, match=message):
        region_spans(regions(gfap_regions()), protein("gfap"))


def test_regions_too_short_but_matching_region_end():
    with pytest.raises(
        ValueError, match="The longest original sequence has a length of 441"
    ):
        region_spans([Region("1", 44), Region("M", 733)], protein("tau_5_8"))


@pytest.mark.parametrize(
    "columns", ["name,regionend,group,short_name", "name,region_end,short_name"]
)
def test_regions_csv_columns(tmp_path, columns):
    file = tmp_path / "regions.csv"
    file.write_text(f"{columns}\nA,10,A,A\n")
    with pytest.raises(ValueError, match="must contain at least the columns"):
        read_regions_csv(file)


def test_regions_csv_invalid_end(tmp_path):
    file = tmp_path / "regions.csv"
    file.write_text("name,region_end,group,short_name\nA,ten,A,A\n")
    with pytest.raises(
        ValueError, match="Line 2 of the regions file has no valid region_end"
    ):
        read_regions_csv(file)


# Sequence track


def gfap_track() -> SequenceTrack:
    return SequenceTrack(
        protein("gfap"),
        list(spans("gfap")),
        u0=100,
        u1=1000,
        v=50,
        thickness=20,
        exon_gap=10,
    )


def test_track_draws_both_exon_variants():
    track = gfap_track()
    assert track.drawn_residues == 390 + 42 + 41
    assert track.residue_width == pytest.approx((900 - 10) / 473)
    # The last residue of the second variant ends the track
    assert track.u_after(SequencePosition(431, Segment.EXON_2)) == pytest.approx(1000)
    # The variants are separated by the gap
    gap = track.u_before(SequencePosition(391, Segment.EXON_2)) - track.u_after(
        SequencePosition(432, Segment.EXON_1)
    )
    assert gap == pytest.approx(10)
    # The first variant follows the residues before the exon without a gap
    assert track.u_before(SequencePosition(391, Segment.EXON_1)) == pytest.approx(
        track.u_after(SequencePosition(390))
    )


def test_track_positions_increase_in_drawing_order():
    for name in ("gfap", "tau_5_8"):
        aligned = protein(name)
        track = SequenceTrack(aligned, list(spans(name)), 0, 1000, 0, 20, 10)
        positions = sorted(
            {
                aligned.locate(isoform, i)
                for isoform in aligned.isoforms
                for i in range(len(isoform))
            },
            key=aligned.order_key,
        )
        us = [track.u_of(position) for position in positions]
        assert all(a < b for a, b in zip(us, us[1:]))
        assert track.u0 < us[0] and us[-1] < track.u1


def test_region_spans_tile_the_track():
    track = gfap_track()
    general = [
        track.span_u(span) for span in track.spans if span.segment == Segment.GENERAL
    ]
    for (_, end), (start, _) in zip(general, general[1:]):
        assert end == pytest.approx(start)
    assert general[0][0] == pytest.approx(100)


# Label placement


def test_spread_keeps_labels_at_their_anchors_if_possible():
    assert spread([10, 50, 90], [10, 10, 10], 0, 100) == [10, 50, 90]


def test_spread_moves_overlapping_labels_symmetrically():
    assert spread([50, 50], [10, 10], 0, 100, spacing=2) == pytest.approx([44, 56])


def test_spread_respects_bounds_and_order():
    rng = random.Random(1)
    for _ in range(200):
        n = rng.randint(1, 30)
        anchors = sorted(rng.uniform(0, 100) for _ in range(n))
        sizes = [rng.uniform(1, 6) for _ in range(n)]
        centers = spread(anchors, sizes, 0, 100, spacing=0.5)
        if sum(sizes) + 0.5 * (n - 1) > 100:
            assert centers is None
            continue
        assert centers[0] - sizes[0] / 2 >= -1e-9
        assert centers[-1] + sizes[-1] / 2 <= 100 + 1e-9
        for i in range(n - 1):
            assert (
                centers[i + 1] - centers[i]
                >= (sizes[i] + sizes[i + 1]) / 2 + 0.5 - 1e-9
            )


def test_spread_is_optimal_for_small_cases():
    # Compare with a brute force search over a grid
    anchors, sizes = [10, 12, 14], [4, 4, 4]
    centers = spread(anchors, sizes, 0, 100)
    cost = sum((c - a) ** 2 for c, a in zip(centers, anchors))
    grid = [x / 2 for x in range(0, 60)]
    best = min(
        sum((c - a) ** 2 for c, a in zip(candidate, anchors))
        for candidate in itertools.product(grid, repeat=3)
        if candidate[1] - candidate[0] >= 4
        and candidate[2] - candidate[1] >= 4
        and candidate[0] >= 2
    )
    assert cost <= best + 1e-9


def elbow(source: float, target: float, level: int) -> list[tuple[float, float]]:
    """A leader line as the bar plot draws it: up to its level, along the sequence, up to the label."""
    height = 1 + level
    return [(source, 0), (source, height), (target, height), (target, 100)]


def test_assign_line_levels_avoids_crossings():
    rng = random.Random(2)
    for _ in range(300):
        n = rng.randint(1, 15)
        sources = sorted(rng.uniform(0, 100) for _ in range(n))
        targets = sorted(rng.uniform(0, 100) for _ in range(n))
        levels = assign_line_levels(
            [(i, s, t) for i, (s, t) in enumerate(zip(sources, targets))]
        )
        lines = [elbow(sources[i], targets[i], levels[i]) for i in range(n)]
        for first, second in itertools.combinations(lines, 2):
            assert not lines_cross(first, second), (first, second)


def test_crossing_check_detects_bad_levels():
    # Two lines running to the left, the outer one on the lower level: its segment crosses the inner one's stem
    assert lines_cross(elbow(50, 10, 0), elbow(40, 20, 1))
    levels = assign_line_levels([("outer", 50, 10), ("inner", 40, 20)])
    assert levels == {"outer": 1, "inner": 0}


def test_stagger():
    assert stagger([10, 20, 30], [5, 5, 5]) == [0, 0, 0]
    assert stagger([10, 12, 14], [5, 5, 5]) == [0, 1, 2]
    assert stagger([10, 13, 16], [5, 5, 5]) == [0, 1, 0]


# Text


def test_text_measurement():
    assert text_lines(
        "<b>PTMs</b><br><span style='color:red'>Phosphorylation</span>"
    ) == ["PTMs", "Phosphorylation"]
    assert text_width("Phosphorylation", 12) == pytest.approx(86.04)
    assert text_width("<b>PTMs</b>", 12) > text_width("PTMs", 12)
    size = measure("Proteolytic<br>Cleavage<br>Frequency", 10)
    assert size.height == pytest.approx(3 * 12.5)
    # Unknown characters count as wide characters instead of being ignored
    assert text_width("α", 10) == pytest.approx(6)
