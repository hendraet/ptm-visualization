"""Overview plot: the protein with a label for every modification site, on the side its modification type is set to.

The labels of a side sit in one row next to the sequence, as close to their sites as possible (see
label_placement.spread), and are connected to them by leader lines. If the labels do not fit in a row reading
normally, they are turned so that they take up less room along the sequence.
"""

from protein_sequencing.plotting.canvas import (
    TEXT_PADDING,
    Canvas,
    Direction,
    PlotTooSmallError,
)
from protein_sequencing.plotting.common import (
    PlotResult,
    draw_legend,
    legend_text,
    make_track,
    plottable_sites,
)
from protein_sequencing.plotting.label_placement import spread
from protein_sequencing.plotting.sequence_track import SequenceTrack
from protein_sequencing.plotting.style import OverviewConfig, PlotStyle, Side
from protein_sequencing.preprocessing.result import (
    ModificationSite,
    PreprocessingResult,
)
from protein_sequencing.protein import Protein
from protein_sequencing.regions import RegionSpan

LEADER_LINE_WIDTH = 1


def create_overview_plot(
    protein: Protein,
    spans: list[RegionSpan],
    result: PreprocessingResult,
    style: PlotStyle,
    config: OverviewConfig = OverviewConfig(),
) -> PlotResult:
    canvas = Canvas(style)
    sites, warnings = plottable_sites(result, style)

    legend = legend_text(sites, style)
    legend_du = 0.0
    if legend is not None:
        legend_du = (
            canvas.text_extent(legend, canvas.screen_horizontal).du + TEXT_PADDING
        )
        draw_legend(canvas, legend, 0, style.depth / 2)

    track = make_track(
        canvas, protein, spans, style, u0=legend_du, u1=style.length, v=style.depth / 2
    )
    track.draw(canvas, style)

    for side in Side:
        side_sites = sorted(
            (site for site in sites if style.style_of(site).side == side),
            key=lambda site: (protein.order_key(site.position), site.modification),
        )
        _draw_labels(canvas, track, side, side_sites, style, config, lower=legend_du)

    return PlotResult(canvas.figure(), warnings, sites)


def _draw_labels(
    canvas: Canvas,
    track: SequenceTrack,
    side: Side,
    sites: list[ModificationSite],
    style: PlotStyle,
    config: OverviewConfig,
    lower: float,
) -> None:
    if not sites:
        return
    anchors = [track.u_of(site.position) for site in sites]
    for direction in (canvas.screen_horizontal, _other(canvas.screen_horizontal)):
        extents = [canvas.text_extent(site.label, direction) for site in sites]
        centers = spread(
            anchors,
            [extent.du for extent in extents],
            lower=lower,
            upper=style.length - TEXT_PADDING,
            spacing=TEXT_PADDING,
        )
        if centers is not None:
            break
    else:
        raise PlotTooSmallError(
            f"Too many modification sites ({len(sites)}) on one side of the sequence to fit their labels."
        )

    sign = side.value
    edge = track.edge(sign)
    available = (style.depth - edge) if sign > 0 else edge
    label_depth = max(extent.dv for extent in extents)
    # Leader lines get longer when labels are moved far from their sites, so that they do not run too flat
    displacement = max(abs(center - anchor) for center, anchor in zip(centers, anchors))
    slack = available - label_depth - config.min_line_length
    if slack < 0:
        raise PlotTooSmallError(
            "The figure is not deep enough for the modification labels next to the sequence."
        )
    leader_length = config.min_line_length + min(slack / 2, displacement / 4)
    stem = config.min_line_length / 4

    label_inner = edge + sign * leader_length
    for site, anchor, center, extent in zip(sites, anchors, centers, extents):
        site_style = style.style_of(site)
        canvas.polyline(
            [
                (anchor, edge),
                (anchor, edge + sign * stem),
                (center, label_inner - sign * stem),
                (center, label_inner - sign * TEXT_PADDING),
            ],
            color=site_style.color,
            width=LEADER_LINE_WIDTH,
            name="leader-line",
        )
        canvas.text(
            center,
            label_inner + sign * extent.dv / 2,
            site.label,
            direction,
            color=site_style.color,
            background=style.highlight_color if style.is_highlighted(site) else None,
            name="ptm-label",
        )


def _other(direction: Direction) -> Direction:
    return Direction.V if direction == Direction.U else Direction.U
