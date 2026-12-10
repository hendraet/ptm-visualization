"""Bar plot: for every group of samples, the fraction of samples in which each modification site was detected.

The sites of each side get one slot each, spread evenly over the whole length of the plot after the axis labels, so
that the bars use all of the room there is (a bar is at most MAX_SLOT_WIDTH font sizes wide, though). Leader lines
connect the sites with the labels of their slots; they run parallel to the sequence on different levels so that they
do not cross (see label_placement.assign_line_levels). Beyond the labels, every group
gets a panel with a bar per slot, the panels of both sides being equally deep. Before the sequence (u < `left`) are
the axis labels of the panels and the legend, which is placed between the panels if it fits there.

Across the sequence, a side with panels consists of (from the center of the sequence outwards):
half the sequence, the leader lines, the labels, the panels with gaps between them and a margin for the outermost
tick label. A side without panels only takes the room needed by the sequence and the legend.
"""

from dataclasses import dataclass

import pandas as pd

from protein_sequencing.plotting.canvas import (
    TEXT_PADDING,
    Box,
    Canvas,
    Direction,
    PlotTooSmallError,
    TextExtent,
)
from protein_sequencing.plotting.common import (
    PlotResult,
    draw_legend,
    legend_text,
    make_track,
    plottable_sites,
)
from protein_sequencing.plotting.label_placement import assign_line_levels
from protein_sequencing.plotting.sequence_track import SequenceTrack
from protein_sequencing.plotting.style import BarConfig, PlotStyle, Side
from protein_sequencing.preprocessing.result import (
    ModificationSite,
    PreprocessingResult,
)
from protein_sequencing.protein import Protein
from protein_sequencing.regions import RegionSpan
from protein_sequencing.text import line_height

# A bar takes up at most this many font sizes (times BarConfig.bar_width), so that a few sites do not get huge bars
MAX_SLOT_WIDTH = 4
# Leader lines: distance of the lowest level from the sequence, spacing between levels, space before the labels
LINE_STEM_BASE = 4
LINE_LEVEL_SPACING = 3
LINE_TOP_MARGIN = 8
# The leader lines take at most this fraction of the depth; with more levels, they are packed closer together
MAX_LINE_AREA_FRACTION = 0.25
GRID_VALUES = (0, 0.25, 0.5, 0.75, 1)
# The tick labels shown, the first one whose labels do not overlap is used
TICK_CHOICES = ((0, 0.5, 1), (0, 1), (1,))
GRID_COLOR = "#D3D3D3"
BAR_OUTLINE_COLOR = "black"


@dataclass(frozen=True)
class _Side:
    """The slots of one side of the sequence."""

    side: Side
    sites: list[ModificationSite]
    anchors: list[float]
    slots: list[float]
    levels: dict[int, int]
    label_depth: float
    # Distance between the centers of neighbouring slots, and the width of the bars (before BarConfig.bar_width)
    pitch: float
    slot_width: float

    @property
    def sign(self) -> int:
        return self.side.value


@dataclass(frozen=True)
class _Layout:
    left: float
    track: SequenceTrack
    sides: list[_Side]
    slot_end: float
    level_spacing: float
    lines_depth: float
    panel_starts: dict[Side, float]
    panel_length: float
    panel_gap: float


@dataclass(frozen=True)
class _Axis:
    """Sizes of the labels before the panels."""

    tick: TextExtent
    groups: dict[str, TextExtent]

    # Tick labels running along v are kept within their panel, those running along u stick out by half their height
    ticks_along_v: bool

    @property
    def du(self) -> float:
        return (
            self.tick.du
            + TEXT_PADDING
            + max(e.du for e in self.groups.values())
            + TEXT_PADDING
        )

    @property
    def tick_overhang(self) -> float:
        return 0 if self.ticks_along_v else self.tick.dv / 2


def create_bar_plot(
    protein: Protein,
    spans: list[RegionSpan],
    result: PreprocessingResult,
    style: PlotStyle,
    config: BarConfig = BarConfig(),
) -> PlotResult:
    canvas = Canvas(style)
    sites, warnings = plottable_sites(result, style)
    groups, group_warnings = _shown_groups(result, config)
    warnings += group_warnings

    frequencies = _frequencies(result, groups)
    relevant = [site for site in sites if (frequencies[site] > 0).any()]
    if not relevant:
        warnings.append(
            "None of the plotted modification sites was detected in the selected groups."
        )
    by_side = {
        side: sorted(
            (site for site in relevant if style.style_of(site).side == side),
            key=lambda site: (protein.order_key(site.position), site.modification),
        )
        for side in Side
    }

    legend = legend_text(relevant, style, config.group_legend)
    legend_extent = (
        canvas.text_extent(legend, canvas.screen_horizontal) if legend else None
    )
    axis = _Axis(
        tick=canvas.text_extent("100%", canvas.screen_horizontal),
        groups={group: canvas.text_extent(group, Direction.V) for group in groups},
        ticks_along_v=canvas.screen_horizontal == Direction.V,
    )
    layout = _layout(
        canvas, protein, spans, style, by_side, len(groups), axis, legend_extent
    )

    layout.track.draw(canvas, style)
    if legend:
        draw_legend(canvas, legend, 0, layout.track.v)

    for side in layout.sides:
        _draw_leader_lines_and_labels(canvas, layout, side, style)
        for index, group in enumerate(groups):
            inner = layout.panel_starts[side.side] + side.sign * index * (
                layout.panel_length + layout.panel_gap
            )
            outer = inner + side.sign * layout.panel_length
            invert = side.side == Side.B and config.invert_side_b
            zero, full = (outer, inner) if invert else (inner, outer)
            _draw_panel(
                canvas,
                layout,
                side,
                style,
                config,
                axis,
                group,
                zero,
                full,
                frequencies.loc[group],
            )

    return PlotResult(canvas.figure(), warnings, relevant, groups)


def _shown_groups(
    result: PreprocessingResult, config: BarConfig
) -> tuple[list[str], list[str]]:
    available = result.groups
    if not available:
        raise ValueError(
            "The bar plot needs groups of samples, but no sample has a group."
        )
    if config.groups is None:
        return available, []
    groups = [group for group in config.groups if group in available]
    if not groups:
        raise ValueError(
            f"None of the selected groups ({', '.join(config.groups)}) has samples in which the protein was measured. "
            f"Groups with samples: {', '.join(available)}"
        )
    warnings = []
    missing = [group for group in config.groups if group not in available]
    if missing:
        warnings.append(
            f"The following groups have no samples in which the protein was measured and are not shown: "
            f"{', '.join(missing)}"
        )
    return groups, warnings


def _frequencies(result: PreprocessingResult, groups: list[str]) -> pd.DataFrame:
    """Fraction of the samples of every group (rows) in which every site (columns) was detected."""
    return (
        result.modifications.astype(float)
        .groupby(result.sample_groups)
        .mean()
        .reindex(groups)
    )


def _layout(
    canvas: Canvas,
    protein: Protein,
    spans: list[RegionSpan],
    style: PlotStyle,
    by_side: dict[Side, list[ModificationSite]],
    n_groups: int,
    axis: _Axis,
    legend: TextExtent | None,
) -> _Layout:
    legend_du = legend.du + TEXT_PADDING if legend else 0
    shared_left = max(axis.du, legend_du)
    layout = _layout_with_left(
        canvas, protein, spans, style, by_side, n_groups, axis, legend, shared_left
    )
    if legend is None or _legend_fits_between_panels(layout, legend, axis):
        return layout
    # The legend would overlap the axis labels, so it gets its own zone before them
    return _layout_with_left(
        canvas,
        protein,
        spans,
        style,
        by_side,
        n_groups,
        axis,
        legend,
        legend_du + axis.du,
    )


def _legend_fits_between_panels(
    layout: _Layout, legend: TextExtent, axis: _Axis
) -> bool:
    """Whether the legend stays clear of the tick labels of the innermost panels, which stick out of them."""
    clearance = legend.dv / 2 + TEXT_PADDING + axis.tick_overhang
    return all(
        abs(start - layout.track.v) >= clearance
        for start in layout.panel_starts.values()
    )


def _layout_with_left(
    canvas: Canvas,
    protein: Protein,
    spans: list[RegionSpan],
    style: PlotStyle,
    by_side: dict[Side, list[ModificationSite]],
    n_groups: int,
    axis: _Axis,
    legend: TextExtent | None,
    left: float,
) -> _Layout:
    slot_area = (left, style.length - TEXT_PADDING)
    min_pitch = canvas.text_extent("X", Direction.V).du + 1

    # Positions along the sequence do not depend on where the sequence is placed across it
    track = make_track(canvas, protein, spans, style, u0=left, u1=style.length, v=0)
    sides = []
    for side, sites in by_side.items():
        if not sites:
            continue
        anchors = [track.u_of(site.position) for site in sites]
        pitch = (slot_area[1] - slot_area[0]) / len(sites)
        if pitch < min_pitch:
            raise PlotTooSmallError(
                f"Too many modification sites ({len(sites)}) on one side of the sequence to fit a bar for each of "
                f"them."
            )
        slots = [slot_area[0] + (i + 0.5) * pitch for i in range(len(sites))]
        levels = assign_line_levels(
            [(i, anchor, slot) for i, (anchor, slot) in enumerate(zip(anchors, slots))]
        )
        label_depth = max(
            canvas.text_extent(site.label, Direction.V).dv for site in sites
        )
        slot_width = min(MAX_SLOT_WIDTH * style.font_size, pitch)
        sides.append(
            _Side(side, sites, anchors, slots, levels, label_depth, pitch, slot_width)
        )

    max_level = max(
        (level for side in sides for level in side.levels.values()), default=0
    )
    level_spacing = LINE_LEVEL_SPACING
    if max_level:
        max_line_area = (
            style.depth * MAX_LINE_AREA_FRACTION - LINE_STEM_BASE - LINE_TOP_MARGIN
        )
        level_spacing = max(1, min(LINE_LEVEL_SPACING, max_line_area / max_level))
    lines_depth = LINE_STEM_BASE + max_level * level_spacing + LINE_TOP_MARGIN

    half_track = style.track_thickness / 2
    legend_half = legend.dv / 2 + TEXT_PADDING if legend else 0
    # Keeps the tick labels of neighbouring panels apart
    panel_gap = 2 * axis.tick_overhang + style.font_size / 2
    outer_margin = axis.tick_overhang + TEXT_PADDING
    min_panel_length = 2 * line_height(style.font_size)
    inner = {side: max(half_track, legend_half) + TEXT_PADDING for side in Side}
    for side in sides:
        inner[side.side] = half_track + lines_depth + side.label_depth + TEXT_PADDING

    if not sides:
        v = style.depth / 2
        panel_length = 0.0
    else:
        stacks = len(sides)
        panel_length = (
            style.depth
            - sum(inner.values())
            - stacks * (outer_margin + (n_groups - 1) * panel_gap)
        ) / (stacks * n_groups)
        if panel_length < min_panel_length:
            raise PlotTooSmallError(
                f"The figure is not deep enough for {n_groups} bar charts on each side of the sequence."
            )
        stack_a = 0.0
        if any(side.side == Side.A for side in sides):
            stack_a = (
                n_groups * panel_length + (n_groups - 1) * panel_gap + outer_margin
            )
        v = style.depth - stack_a - inner[Side.A]

    if v - inner[Side.B] < -1e-6 or v + inner[Side.A] > style.depth + 1e-6:
        raise PlotTooSmallError(
            "The figure is not deep enough for the sequence and its legend."
        )

    track = make_track(canvas, protein, spans, style, u0=left, u1=style.length, v=v)
    return _Layout(
        left=left,
        track=track,
        sides=sides,
        slot_end=slot_area[1],
        level_spacing=level_spacing,
        lines_depth=lines_depth,
        panel_starts={side.side: v + side.sign * inner[side.side] for side in sides},
        panel_length=panel_length,
        panel_gap=panel_gap,
    )


def _draw_leader_lines_and_labels(
    canvas: Canvas, layout: _Layout, side: _Side, style: PlotStyle
) -> None:
    sign = side.sign
    edge = layout.track.edge(sign)
    label_inner = edge + sign * layout.lines_depth
    for index, (site, anchor, slot) in enumerate(
        zip(side.sites, side.anchors, side.slots)
    ):
        site_style = style.style_of(site)
        level_v = edge + sign * (
            LINE_STEM_BASE + side.levels[index] * layout.level_spacing
        )
        canvas.polyline(
            [
                (anchor, edge),
                (anchor, level_v),
                (slot, level_v),
                (slot, label_inner - sign),
            ],
            color=site_style.color,
            name="leader-line",
        )
        extent = canvas.text_extent(site.label, Direction.V)
        canvas.text(
            slot,
            label_inner + sign * (TEXT_PADDING / 2 + extent.dv / 2),
            site.label,
            Direction.V,
            color=site_style.color,
            background=style.highlight_color if style.is_highlighted(site) else None,
            name="ptm-label",
        )


def _draw_panel(
    canvas: Canvas,
    layout: _Layout,
    side: _Side,
    style: PlotStyle,
    config: BarConfig,
    axis: _Axis,
    group: str,
    zero: float,
    full: float,
    frequencies: pd.Series,
) -> None:
    def v_of(value: float) -> float:
        return zero + value * (full - zero)

    for value in GRID_VALUES:
        canvas.polyline(
            [(layout.left, v_of(value)), (layout.slot_end, v_of(value))],
            color=GRID_COLOR,
            name="grid-line",
        )

    for ticks in TICK_CHOICES:
        placed = _place_ticks(canvas, axis, ticks, zero, full)
        if placed is not None:
            break
    else:
        placed = []
    for text, extent, v in placed:
        canvas.text(
            layout.left - TEXT_PADDING - extent.du / 2,
            v,
            text,
            canvas.screen_horizontal,
            name="tick-label",
        )

    panel_length = abs(full - zero)
    group_extent = axis.groups[group]
    if group_extent.dv > panel_length + layout.panel_gap - TEXT_PADDING:
        raise PlotTooSmallError(
            f"The figure is not deep enough for the group name '{group}'."
        )
    canvas.text(
        layout.left - TEXT_PADDING - axis.tick.du - TEXT_PADDING - group_extent.du / 2,
        (zero + full) / 2,
        group,
        Direction.V,
        color=config.group_colors.get(group, "black"),
        name="group-label",
    )

    group_color = config.group_colors.get(group)
    bar_half = side.slot_width * config.bar_width / 2
    for site, slot in zip(side.sites, side.slots):
        frequency = float(frequencies[site])
        if frequency > 0:
            canvas.rect(
                Box(
                    slot - bar_half,
                    min(zero, v_of(frequency)),
                    slot + bar_half,
                    max(zero, v_of(frequency)),
                ),
                fill=group_color or style.style_of(site).color,
                line_color=BAR_OUTLINE_COLOR,
                name="bar",
            )
        else:
            # Measured, but never detected in this group
            canvas.polyline(
                [(slot - bar_half, zero), (slot + bar_half, zero)],
                color=BAR_OUTLINE_COLOR,
                name="bar",
            )


def _place_ticks(
    canvas: Canvas, axis: _Axis, ticks: tuple[float, ...], zero: float, full: float
) -> list[tuple[str, TextExtent, float]] | None:
    """Labels and centers of the ticks, or None if they would overlap."""
    low, high = min(zero, full), max(zero, full)
    placed = []
    for value in ticks:
        text = f"{value:.0%}"
        extent = canvas.text_extent(text, canvas.screen_horizontal)
        v = zero + value * (full - zero)
        if axis.ticks_along_v:
            v = min(max(v, low + extent.dv / 2), high - extent.dv / 2)
        placed.append((text, extent, v))
    ordered = sorted(placed, key=lambda tick: tick[2])
    for (_, a, va), (_, b, vb) in zip(ordered, ordered[1:]):
        if vb - va < (a.dv + b.dv) / 2 + TEXT_PADDING:
            return None
    return placed
