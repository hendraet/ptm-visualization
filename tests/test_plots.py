from dataclasses import replace

import pytest

from protein_sequencing.plotting.bar import create_bar_plot
from protein_sequencing.plotting.canvas import PlotTooSmallError
from protein_sequencing.plotting.common import UNPLOTTED_MODIFICATIONS_WARNING
from protein_sequencing.plotting.details import (
    create_details_plot,
    interpolate,
    readable_text_color,
)
from protein_sequencing.plotting.overview import create_overview_plot
from protein_sequencing.plotting.style import (
    BarConfig,
    ColorScale,
    DetailsConfig,
    GroupLegend,
    GroupStyle,
    Orientation,
    Side,
)
from tests.conftest import DATASETS, protein, result, spans
from tests.geometry import assert_readable, polylines, shape_rects, text_rects

PLOTS = {
    "overview": create_overview_plot,
    "bar": create_bar_plot,
    "details": create_details_plot,
}
# (length, depth, font size): PROTzilla's default size (300 x 150 mm, 9 pt), the old default and a large one
SIZES = [(1134, 567, 12), (1200, 1000, 12), (1700, 850, 16)]


def plot(name, kind, style, config=None):
    args = (protein(name), list(spans(name)), result(name), style)
    return PLOTS[kind](*args) if config is None else PLOTS[kind](*args, config)


@pytest.mark.parametrize("size", SIZES, ids=lambda size: "x".join(map(str, size)))
@pytest.mark.parametrize("orientation", list(Orientation), ids=lambda o: o.value)
@pytest.mark.parametrize("kind", PLOTS)
@pytest.mark.parametrize("name", DATASETS)
def test_plots_are_readable(name, kind, orientation, size, style):
    length, depth, font_size = size
    style = replace(
        style, length=length, depth=depth, font_size=font_size, orientation=orientation
    )
    plot_result = plot(name, kind, style)
    figure = plot_result.figure

    if orientation == Orientation.HORIZONTAL:
        assert (figure.layout.width, figure.layout.height) == (length, depth)
    else:
        assert (figure.layout.width, figure.layout.height) == (depth, length)
    assert_readable(figure)

    # Every plotted site has exactly one label
    labels = sorted(
        rect.text for rect in text_rects(figure) if rect.name == "ptm-label"
    )
    assert labels == sorted(site.label for site in plot_result.plotted_sites)
    if kind == "details":
        cleavage_labels = sorted(
            rect.text for rect in text_rects(figure) if rect.name == "cleavage-label"
        )
        assert cleavage_labels == sorted(
            site.label for site in result(name).cleavage_sites
        )

    # Region labels lie within a region of the sequence
    regions = [rect for rect in shape_rects(figure) if rect.name == "region"]
    for label in (rect for rect in text_rects(figure) if rect.name == "region-label"):
        assert any(label.within(region) for region in regions), label


@pytest.mark.parametrize("orientation", list(Orientation), ids=lambda o: o.value)
@pytest.mark.parametrize("kind", PLOTS)
def test_too_small_figures_raise(kind, orientation, style):
    style = replace(style, length=300, depth=120, orientation=orientation)
    with pytest.raises(PlotTooSmallError):
        plot("tau_5_8", kind, style)


@pytest.mark.parametrize("kind", PLOTS)
@pytest.mark.parametrize("size", [(900, 450), (700, 700), (1000, 300)], ids=str)
def test_small_figures_are_readable_or_raise(kind, size, style):
    for orientation in Orientation:
        small = replace(style, length=size[0], depth=size[1], orientation=orientation)
        try:
            plot_result = plot("gfap_extended", kind, small)
        except PlotTooSmallError:
            continue
        assert_readable(plot_result.figure)


def test_overview_draws_sites_on_their_configured_side(style):
    figure = plot("gfap", "overview", style).figure
    track = next(rect for rect in shape_rects(figure) if rect.name == "region")
    for label in text_rects(figure):
        if label.name != "ptm-label":
            continue
        above = label.y0 >= track.y1
        # Phosphorylations are configured for side A (above), the rest for side B
        assert above == (label.text[0] in "ST"), label


def test_overview_leader_lines_start_at_the_sequence(style):
    figure = plot("tau_7_8", "overview", style).figure
    track_top = max(rect.y1 for rect in shape_rects(figure) if rect.name == "region")
    track_bottom = min(rect.y0 for rect in shape_rects(figure) if rect.name == "region")
    for line in polylines(figure, "leader-line"):
        assert line[0][1] in (pytest.approx(track_top), pytest.approx(track_bottom))


def test_unplotted_modification_types_are_reported(style):
    # TAU contains oxidations, which are not configured
    assert (
        UNPLOTTED_MODIFICATIONS_WARNING in plot("tau_7_8", "overview", style).warnings
    )
    assert plot("gfap", "overview", style).warnings == []


def test_bar_plot_frequencies_relative_to_all_measured_samples(style):
    gfap = result("gfap")
    figure = plot("gfap", "bar", style).figure
    # The "fail" group was measured but has no modification at all, it is shown with empty bars
    groups = {rect.text for rect in text_rects(figure) if rect.name == "group-label"}
    assert groups == set(gfap.groups) == {"clean", "old", "exon", "fail"}
    frequencies = gfap.modifications.astype(float).groupby(gfap.sample_groups).mean()
    assert (frequencies.loc["fail"] == 0).all()
    assert frequencies.loc["exon"].max() == 1


def test_bar_plot_selected_groups(style):
    plot_result = plot("gfap", "bar", style, BarConfig(groups=("old", "missing")))
    groups = {
        rect.text
        for rect in text_rects(plot_result.figure)
        if rect.name == "group-label"
    }
    assert groups == {"old"}
    assert plot_result.shown_groups == ["old"]
    assert any("missing" in warning for warning in plot_result.warnings)
    with pytest.raises(ValueError, match="Groups with samples"):
        plot("gfap", "bar", style, BarConfig(groups=("Old",)))


@pytest.mark.parametrize("name", DATASETS)
def test_bar_plot_spreads_the_bars_over_the_whole_length(name, style):
    figure = plot(name, "bar", style).figure
    grid = polylines(figure, "grid-line")
    grid_start = min(x for line in grid for x, _ in line)
    grid_end = max(x for line in grid for x, _ in line)
    bars = [rect for rect in shape_rects(figure) if rect.name == "bar"]
    # Whatever part of the sequence the sites are in, the first and last bars sit at both ends of the grid
    slot = (grid_end - grid_start) / max(len(bars) // len(result(name).groups), 1)
    assert min(bar.x0 for bar in bars) - grid_start < slot
    assert grid_end - max(bar.x1 for bar in bars) < slot


@pytest.mark.parametrize("orientation", list(Orientation), ids=lambda o: o.value)
def test_bar_plot_colors_groups(style, orientation):
    style = replace(style, orientation=orientation)
    colors = {"clean": "#00AA00", "old": "#0000AA"}
    config = BarConfig(
        group_colors=colors,
        group_legend=GroupLegend("Condition", (("healthy", "#00AA00"),)),
    )
    figure = plot("gfap", "bar", style, config).figure
    assert_readable(figure)
    labels = {
        annotation.text: annotation.font.color
        for annotation in figure.layout.annotations
        if annotation.name == "group-label"
    }
    assert labels == {
        "clean": "#00AA00",
        "old": "#0000AA",
        "exon": "black",
        "fail": "black",
    }
    fills = {
        shape.fillcolor
        for shape in figure.layout.shapes
        if shape.name == "bar" and shape.fillcolor
    }
    # Bars of colored groups take the group color, the others keep the color of their modification type
    assert {"#00AA00", "#0000AA"} <= fills
    assert fills - {"#00AA00", "#0000AA"}
    legend = next(a for a in figure.layout.annotations if a.name == "legend")
    assert "<b>Condition</b>" in legend.text
    assert '<span style="color:#00AA00">healthy</span>' in legend.text


@pytest.mark.parametrize("orientation", list(Orientation), ids=lambda o: o.value)
def test_details_plot_shows_group_legend(style, orientation):
    style = replace(style, orientation=orientation)
    config = DetailsConfig(
        group_legend=GroupLegend("Condition", (("healthy", "#00AA00"),))
    )
    figure = plot("gfap", "details", style, config).figure
    assert_readable(figure)
    legend = next(a for a in figure.layout.annotations if a.name == "group-legend")
    assert "<b>Condition</b>" in legend.text


def test_bar_plot_only_shows_sites_detected_in_the_shown_groups(style):
    plot_result = plot("gfap", "bar", style, BarConfig(groups=("fail",)))
    assert plot_result.plotted_sites == []


def test_details_plot_merges_groups(style):
    config = DetailsConfig(
        groups=(GroupStyle("all", ("clean", "old", "exon", "fail"), "#123456"),)
    )
    plot_result = plot("gfap", "details", style, config)
    labels = {
        rect.text
        for rect in text_rects(plot_result.figure)
        if rect.name == "group-label"
    }
    assert labels == {"all"}
    assert plot_result.shown_groups == ["all"]


def test_details_plot_threshold(style):
    everything = plot("tau_7_8", "details", style).plotted_sites
    frequent = plot(
        "tau_7_8", "details", style, DetailsConfig(modification_threshold=10)
    ).plotted_sites
    counts = result("tau_7_8").modifications.sum()
    assert set(frequent) == {site for site in everything if counts[site] >= 10}
    assert len(frequent) < len(everything)


def test_details_plot_places_blocks_in_the_regions_of_their_sites(style):
    figure = plot("tau_7_8", "details", style).figure
    block_labels = [
        rect.text for rect in text_rects(figure) if rect.name == "block-label"
    ]
    # 305 is the last residue before a cut in R3 (not the C-terminal region, as the old version showed it)
    assert block_labels == [
        "N1",
        "Mid",
        "PRR",
        "R1",
        "R2",
        "R3",
        "R4",
        "C-term",
        "N2",
        "Mid",
        "R3",
    ]


def test_details_plot_without_cleavages_uses_one_side(style):
    # SATB1 has no cleavages
    figure = plot("satb1", "details", style).figure
    assert not [rect for rect in text_rects(figure) if rect.name == "cleavage-label"]
    track = next(rect for rect in shape_rects(figure) if rect.name == "region")
    cells = [rect for rect in shape_rects(figure) if rect.name == "cell"]
    assert all(cell.y0 > track.y1 for cell in cells)


def test_details_plot_ptms_on_side_b(style):
    figure = plot("gfap", "details", style, DetailsConfig(ptm_side=Side.B)).figure
    track = next(rect for rect in shape_rects(figure) if rect.name == "region")
    markers = [rect for rect in shape_rects(figure) if rect.name == "ptm-marker"]
    assert markers and all(marker.y1 < track.y0 for marker in markers)
    assert_readable(figure)


def test_details_plot_rotated_region_labels(style):
    figure = plot("gfap", "details", style, DetailsConfig(region_label_angle=30)).figure
    assert all(
        annotation.textangle == -30
        for annotation in figure.layout.annotations
        if annotation.name == "block-label"
    )


def test_interpolate():
    scale = ColorScale("#000000", "#808080", "#FFFFFF")
    assert interpolate(scale, 0) == "#000000"
    assert interpolate(scale, 0.5) == "#808080"
    assert interpolate(scale, 1) == "#FFFFFF"
    assert interpolate(scale, 0.25) == "#404040"
    assert interpolate(scale, 2) == "#FFFFFF"


def test_readable_text_color():
    assert readable_text_color("#FFFF33") == "black"
    assert readable_text_color("#1740B6") == "white"
    assert readable_text_color("lightgrey") == "black"
