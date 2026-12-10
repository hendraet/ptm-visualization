"""Details plot: heatmaps of how often each modification and cleavage site was detected per group of samples.

Modification sites are shown on `config.ptm_side` of the sequence and cleavage sites on the other side. The sites of
a side are grouped into blocks by the region they lie in; each block is a heatmap with a column per site and a row per
group, labelled with the region's name. Leader lines connect the columns with the sites on the sequence.

Along the sequence (u), the layout consists of the group labels and the legend of modification types before the
heatmaps and the color scales after them. Across the sequence (v), each side holds, from the sequence outwards: the
leader lines, the site labels (in two staggered rows if the columns are narrower than the labels), the modification
type markers (modification side only), the heatmap rows and the region labels.
"""

from dataclasses import dataclass, replace
from itertools import cycle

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
    group_legend_text,
    legend_text,
    make_track,
    plottable_sites,
)
from protein_sequencing.plotting.label_placement import stagger
from protein_sequencing.plotting.sequence_track import SequenceTrack
from protein_sequencing.plotting.style import (
    DEFAULT_GROUP_COLORS,
    ColorScale,
    DetailsConfig,
    GroupStyle,
    PlotStyle,
    Side,
)
from protein_sequencing.preprocessing.result import (
    ModificationSite,
    PreprocessingResult,
)
from protein_sequencing.protein import Protein
from protein_sequencing.regions import RegionSpan, span_of
from protein_sequencing.text import line_height

# Cells are at most this many font sizes wide (columns) and deep (rows), so that a few sites do not get huge cells
MAX_CELL_LENGTH = 3
MAX_ROW_DEPTH = 2.5
# Depth of the leader lines between the sequence and the labels, the minimum and maximum
MIN_LEADER_DEPTH = 2
MAX_LEADER_DEPTH = 150
# Length of the straight parts of the leader lines at both ends
LEADER_STEM = 8
CELL_OUTLINE_COLOR = "#808080"
DIVIDER_COLOR = "black"
DIVIDER_WIDTH = 3
COLOR_BAR_THICKNESS = 15
COLOR_BAR_MIN_LENGTH = 60
COLOR_BAR_MAX_LENGTH = 150
COLOR_BAR_STEPS = 50
SCALE_TICKS = (0, 0.5, 1)


@dataclass(frozen=True)
class _Block:
    """The sites of one region, which are shown in one heatmap."""

    span: RegionSpan
    sites: list


@dataclass(frozen=True)
class _Heatmap:
    """Everything drawn on one side of the sequence."""

    side: Side
    blocks: list[_Block]
    values: pd.DataFrame  # groups x sites
    labels: list[str]
    label_colors: list[str]
    highlighted: list[bool]
    scale: ColorScale
    legend_title: str
    is_ptm: bool

    @property
    def sites(self) -> list:
        return [site for block in self.blocks for site in block.sites]

    @property
    def sign(self) -> int:
        return self.side.value


@dataclass(frozen=True)
class _RegionLabel:
    text: str
    u: float
    extent: TextExtent
    level: int


@dataclass
class _Side:
    """The layout of one side of the sequence, see the module documentation for its zones."""

    heatmap: _Heatmap
    # Center of the column of every site, the column width and the columns of every block
    columns: list[float]
    column_width: float
    block_columns: list[list[float]]
    two_label_rows: bool
    label_depth: float
    marker_depth: float
    region_labels: list[_RegionLabel]
    region_label_depth: float
    # The depth of everything from the labels outwards, set once the depth of the heatmap rows is known
    depth: float = 0.0

    @property
    def label_zone(self) -> float:
        rows = 2 if self.two_label_rows else 1
        return rows * (self.label_depth + TEXT_PADDING)

    @property
    def marker_zone(self) -> float:
        return self.marker_depth + TEXT_PADDING if self.marker_depth else 0

    @property
    def region_zone(self) -> float:
        levels = max((label.level for label in self.region_labels), default=-1) + 1
        return levels * (self.region_label_depth + TEXT_PADDING) + TEXT_PADDING

    @property
    def fixed_depth(self) -> float:
        """Depth of the labels, markers and region labels, i.e. everything but the leader lines and the rows."""
        return self.label_zone + self.marker_zone + TEXT_PADDING + self.region_zone


def create_details_plot(
    protein: Protein,
    spans: list[RegionSpan],
    result: PreprocessingResult,
    style: PlotStyle,
    config: DetailsConfig = DetailsConfig(),
) -> PlotResult:
    canvas = Canvas(style)
    sites, warnings = plottable_sites(result, style)
    groups, group_warnings = _shown_groups(result, config)
    warnings += group_warnings
    detected = result.modifications[sites].sum()
    ptm_sites = [
        site for site in sites if detected[site] >= config.modification_threshold
    ]
    ptm_sites.sort(
        key=lambda site: (protein.order_key(site.position), site.modification)
    )
    cleavage_sites = sorted(
        result.cleavage_sites, key=lambda site: protein.order_key(site.first)
    )
    if not ptm_sites and not cleavage_sites:
        warnings.append("Neither modification nor cleavage sites to show.")

    sample_groups = _display_groups(result, groups)
    heatmaps = []
    if ptm_sites:
        heatmaps.append(
            _Heatmap(
                side=config.ptm_side,
                blocks=_blocks(ptm_sites, spans, lambda site: site.position),
                values=result.modifications[ptm_sites]
                .astype(float)
                .groupby(sample_groups)
                .mean(),
                labels=[site.label for site in ptm_sites],
                label_colors=[style.style_of(site).color for site in ptm_sites],
                highlighted=[style.is_highlighted(site) for site in ptm_sites],
                scale=config.ptm_scale,
                legend_title=config.ptm_legend_title,
                is_ptm=True,
            )
        )
    if cleavage_sites:
        heatmaps.append(
            _Heatmap(
                side=config.ptm_side.other,
                blocks=_blocks(cleavage_sites, spans, lambda site: site.first),
                values=result.cleavages[cleavage_sites].groupby(sample_groups).mean(),
                labels=[site.label for site in cleavage_sites],
                label_colors=[config.cleavage_label_color for _ in cleavage_sites],
                highlighted=[
                    site.label in config.highlighted_cleavages
                    for site in cleavage_sites
                ],
                scale=config.cleavage_scale,
                legend_title=config.cleavage_legend_title,
                is_ptm=False,
            )
        )
    heatmaps = [_reindexed(heatmap, groups) for heatmap in heatmaps]

    _Layout(canvas, protein, spans, style, config, groups, heatmaps, ptm_sites).draw()
    return PlotResult(
        canvas.figure(), warnings, ptm_sites, [group.name for group in groups]
    )


def _shown_groups(
    result: PreprocessingResult, config: DetailsConfig
) -> tuple[list[GroupStyle], list[str]]:
    available = result.groups
    if not available:
        raise ValueError(
            "The details plot needs groups of samples, but no sample has a group."
        )
    if config.groups is None:
        return [
            GroupStyle(group, (group,), color)
            for group, color in zip(available, cycle(DEFAULT_GROUP_COLORS))
        ], []
    groups = [group for group in config.groups if set(group.members) & set(available)]
    if not groups:
        raise ValueError(
            f"None of the selected groups ({', '.join(group.name for group in config.groups)}) has samples in which "
            f"the protein was measured. Groups with samples: {', '.join(available)}"
        )
    warnings = []
    missing = [group.name for group in config.groups if group not in groups]
    if missing:
        warnings.append(
            f"The following groups have no samples in which the protein was measured and are not shown: "
            f"{', '.join(missing)}"
        )
    return groups, warnings


def _display_groups(result: PreprocessingResult, groups: list[GroupStyle]) -> pd.Series:
    """The displayed group of every sample (missing for samples that are not shown)."""
    display = {member: group.name for group in groups for member in group.members}
    return result.sample_groups.map(display)


def _reindexed(heatmap: _Heatmap, groups: list[GroupStyle]) -> _Heatmap:
    return replace(
        heatmap, values=heatmap.values.reindex([group.name for group in groups])
    )


def _blocks(sites: list, spans: list[RegionSpan], position_of) -> list[_Block]:
    blocks: list[_Block] = []
    for site in sites:
        span = span_of(spans, position_of(site))
        if blocks and blocks[-1].span == span:
            blocks[-1].sites.append(site)
        else:
            blocks.append(_Block(span, [site]))
    return blocks


def interpolate(scale: ColorScale, value: float) -> str:
    """Color of a value between 0 and 1 on a scale running from low over mid to high."""
    value = min(max(float(value), 0.0), 1.0)
    if value <= 0.5:
        start, end, fraction = scale.low, scale.mid, value * 2
    else:
        start, end, fraction = scale.mid, scale.high, (value - 0.5) * 2
    start_rgb, end_rgb = _rgb(start), _rgb(end)
    mixed = [round(a + (b - a) * fraction) for a, b in zip(start_rgb, end_rgb)]
    return "#{:02X}{:02X}{:02X}".format(*mixed)


def _rgb(color: str) -> tuple[int, int, int]:
    color = color.lstrip("#")
    if len(color) == 3:
        color = "".join(char * 2 for char in color)
    return tuple(int(color[i : i + 2], 16) for i in (0, 2, 4))


def readable_text_color(background: str) -> str:
    """Black or white, whichever is easier to read on the background (based on its perceived brightness)."""
    try:
        red, green, blue = _rgb(background)
    except ValueError:
        return "black"
    return "black" if red * 0.299 + green * 0.587 + blue * 0.114 > 130 else "white"


class _Layout:
    """Computes the positions of everything and draws it."""

    def __init__(
        self,
        canvas: Canvas,
        protein: Protein,
        spans: list[RegionSpan],
        style: PlotStyle,
        config: DetailsConfig,
        groups: list[GroupStyle],
        heatmaps: list[_Heatmap],
        ptm_sites: list[ModificationSite],
    ):
        self.canvas = canvas
        self.protein = protein
        self.spans = spans
        self.style = style
        self.config = config
        self.groups = groups
        self.heatmaps = heatmaps
        self.font = style.font_size
        self.line = line_height(style.font_size)

        self.legend = legend_text(ptm_sites, style)
        self.legend_extent = (
            canvas.text_extent(self.legend, canvas.screen_horizontal)
            if self.legend
            else None
        )
        legend_du = self.legend_extent.du + TEXT_PADDING if self.legend else 0

        self.group_du = (
            max(canvas.text_extent(group.name, Direction.U).du for group in groups)
            + 2 * TEXT_PADDING
        )
        # The legend of the group colors is placed with the color scale of the last heatmap, since the space next
        # to the sequence is needed for the legend of the modification types
        self.group_legend = group_legend_text(config.group_legend) if heatmaps else None
        self.group_legend_extent = (
            canvas.text_extent(self.group_legend, canvas.screen_horizontal)
            if self.group_legend
            else None
        )
        self.group_legend_side = heatmaps[-1].side if self.group_legend else None
        self.color_bar_du = max(
            [self._color_bar_size(heatmap.legend_title).du for heatmap in heatmaps]
            + ([self.group_legend_extent.du] if self.group_legend else []),
            default=0,
        )
        self.columns_start = max(self.group_du, legend_du) + TEXT_PADDING
        self.columns_end = (
            style.length - self.color_bar_du - 2 * TEXT_PADDING
            if heatmaps
            else style.length
        )
        self.legend_du = legend_du

    # Along the sequence

    def _layout_side(self, heatmap: _Heatmap, anchors: list[float]) -> _Side:
        """Place the columns of all blocks as close as possible to their sites and size the zones of the side."""
        n_columns = len(heatmap.sites)
        n_gaps = len(heatmap.blocks) - 1
        available = self.columns_end - self.columns_start
        width = min(MAX_CELL_LENGTH * self.font, available / (n_columns + n_gaps))
        # Labels run across the columns, so they need one line height per column, or two columns in two rows
        two_rows = width < self.line + 1
        if two_rows and 2 * width < self.line + TEXT_PADDING:
            what = "modification" if heatmap.is_ptm else "cleavage"
            raise PlotTooSmallError(
                f"Too many {what} sites ({n_columns}) to fit a column for each of them in the details plot."
            )
        total = (n_columns + n_gaps) * width
        center = sum(anchors) / len(anchors)
        start = min(
            max(center - total / 2, self.columns_start), self.columns_end - total
        )

        block_columns = []
        index = 0
        for block_index, block in enumerate(heatmap.blocks):
            block_columns.append(
                [
                    start + (index + i + block_index + 0.5) * width
                    for i in range(len(block.sites))
                ]
            )
            index += len(block.sites)
        region_labels = self._region_labels(heatmap, block_columns, width)
        return _Side(
            heatmap=heatmap,
            columns=[u for columns in block_columns for u in columns],
            column_width=width,
            block_columns=block_columns,
            two_label_rows=two_rows,
            label_depth=max(
                self.canvas.text_extent(label, Direction.V).dv
                for label in heatmap.labels
            ),
            marker_depth=self.config.ptm_marker_length if heatmap.is_ptm else 0,
            region_labels=region_labels,
            region_label_depth=max(
                (label.extent.dv for label in region_labels), default=0
            ),
        )

    # Across the sequence

    def _region_labels(
        self, heatmap: _Heatmap, block_columns: list[list[float]], width: float
    ) -> list[_RegionLabel]:
        """A label per block, with the short name of the region if the name is wider than the block, on several
        levels if neighbouring labels would overlap."""
        texts, centers, extents = [], [], []
        for block, columns in zip(heatmap.blocks, block_columns):
            u0, u1 = columns[0] - width / 2, columns[-1] + width / 2
            region = block.span.region
            text = region.name
            if not text or self._region_extent(text).du > u1 - u0:
                text = region.short_name or region.name
            if not text:
                continue
            extent = self._region_extent(text)
            low = TEXT_PADDING + extent.du / 2
            high = max(low, self.columns_end - extent.du / 2)
            texts.append(text)
            centers.append(min(max((u0 + u1) / 2, low), high))
            extents.append(extent)
        levels = stagger(centers, [extent.du for extent in extents], TEXT_PADDING)
        return [_RegionLabel(*label) for label in zip(texts, centers, extents, levels)]

    def _region_extent(self, text: str) -> TextExtent:
        return self.canvas.text_extent(
            text, Direction.U, rotation=self.config.region_label_angle
        )

    def draw(self) -> None:
        canvas, style = self.canvas, self.style
        n_rows = len(self.groups)
        # Positions along the sequence do not depend on where it is placed across it
        probe = make_track(
            canvas,
            self.protein,
            self.spans,
            style,
            u0=self.legend_du,
            u1=style.length,
            v=0,
        )

        sides: dict[Side, _Side] = {}
        for heatmap in self.heatmaps:
            anchors = [self._anchor(probe, heatmap, site) for site in heatmap.sites]
            sides[heatmap.side] = self._layout_side(heatmap, anchors)

        half = style.track_thickness / 2
        legend_half = self.legend_extent.dv / 2 + TEXT_PADDING if self.legend else 0
        min_leader = MIN_LEADER_DEPTH * self.font
        empty_sides = sum(
            max(half, legend_half) + TEXT_PADDING for side in Side if side not in sides
        )

        def side_depth(side: _Side, row_depth: float) -> float:
            # The color scale sits next to the labels, markers, heatmap and region labels of its side and may need
            # more room than they do
            content = side.fixed_depth + n_rows * row_depth
            return max(content, self._right_column_depth(side.heatmap))

        def total_depth(row_depth: float) -> float:
            return empty_sides + sum(
                half + min_leader + side_depth(side, row_depth)
                for side in sides.values()
            )

        row_depth = MAX_ROW_DEPTH * self.font
        while sides and total_depth(row_depth) > style.depth:
            row_depth -= 0.5
            if row_depth < self.line:
                raise PlotTooSmallError(
                    f"The figure is not deep enough for heatmaps with {n_rows} groups on "
                    f"{'both sides' if len(sides) == 2 else 'one side'} of the sequence."
                )
        for side in sides.values():
            side.depth = side_depth(side, row_depth)
            # The legend of the modification types must not reach the group labels before the heatmap rows
            if legend_half > half + min_leader + side.label_zone + side.marker_zone:
                raise PlotTooSmallError(
                    "The figure is not deep enough for the legend of the modification types."
                )

        free = style.depth - total_depth(row_depth)
        leader = min_leader + min(
            free / max(len(sides), 1), MAX_LEADER_DEPTH - min_leader
        )
        extents = {
            side: (
                half + leader + sides[side].depth
                if side in sides
                else max(half, legend_half) + TEXT_PADDING
            )
            for side in Side
        }
        # Center the content across the sequence
        v = (style.depth - extents[Side.A] - extents[Side.B]) / 2 + extents[Side.B]
        track = make_track(
            canvas,
            self.protein,
            self.spans,
            style,
            u0=self.legend_du,
            u1=style.length,
            v=v,
        )
        track.draw(canvas, style)
        if self.legend:
            draw_legend(canvas, self.legend, 0, v)

        for side in sides.values():
            self._draw_side(track, side, leader, row_depth)

    def _anchor(self, track: SequenceTrack, heatmap: _Heatmap, site) -> float:
        if heatmap.is_ptm:
            return track.u_of(site.position)
        return (track.u_after(site.first) + track.u_after(site.last)) / 2

    def _draw_side(
        self, track: SequenceTrack, side: _Side, leader: float, row_depth: float
    ) -> None:
        canvas, style, config = self.canvas, self.style, self.config
        heatmap = side.heatmap
        sign = heatmap.sign
        width = side.column_width
        edge = track.edge(sign)
        label_inner = edge + sign * leader
        markers_inner = label_inner + sign * side.label_zone
        rows_inner = markers_inner + sign * (side.marker_zone + TEXT_PADDING)
        rows_outer = rows_inner + sign * len(self.groups) * row_depth
        regions_inner = rows_outer + sign * TEXT_PADDING

        columns = side.columns
        for index, (site, u) in enumerate(zip(heatmap.sites, columns)):
            row_offset = 0.0
            if side.two_label_rows and index % 2 == 1:
                row_offset = side.label_depth + TEXT_PADDING
            label_start = label_inner + sign * row_offset
            color = heatmap.label_colors[index]
            extent = canvas.text_extent(heatmap.labels[index], Direction.V)
            self._draw_leader(
                track, heatmap, site, u, edge, label_inner, label_start, color
            )
            canvas.text(
                u,
                label_start + sign * (TEXT_PADDING / 2 + extent.dv / 2),
                heatmap.labels[index],
                Direction.V,
                color=color,
                background=(
                    self._highlight_color(heatmap)
                    if heatmap.highlighted[index]
                    else None
                ),
                name="ptm-label" if heatmap.is_ptm else "cleavage-label",
            )
            if heatmap.is_ptm:
                canvas.rect(
                    _box(
                        u - width / 2,
                        markers_inner,
                        u + width / 2,
                        markers_inner + sign * config.ptm_marker_length,
                    ),
                    fill=style.style_of(site).color,
                    line_color=CELL_OUTLINE_COLOR,
                    name="ptm-marker",
                )

        # Rows are ordered as they are read: top to bottom (horizontal) or left to right (vertical). Row 0 is the one
        # closest to the sequence.
        first_group_outermost = canvas.horizontal == (sign > 0)
        for index, group in enumerate(self.groups):
            row = len(self.groups) - 1 - index if first_group_outermost else index
            v0 = rows_inner + sign * row * row_depth
            v1 = v0 + sign * row_depth
            self._draw_group_label(group, v0, v1)
            for site, u in zip(heatmap.sites, columns):
                canvas.rect(
                    _box(u - width / 2, v0, u + width / 2, v1),
                    fill=interpolate(
                        heatmap.scale, heatmap.values.loc[group.name, site]
                    ),
                    line_color=CELL_OUTLINE_COLOR,
                    name="cell",
                )

        for block, next_block in zip(side.block_columns, side.block_columns[1:]):
            u = (block[-1] + next_block[0]) / 2
            canvas.rect(
                _box(
                    u - DIVIDER_WIDTH / 2, rows_inner, u + DIVIDER_WIDTH / 2, rows_outer
                ),
                fill=DIVIDER_COLOR,
                name="divider",
            )

        for label in side.region_labels:
            level_offset = label.level * (side.region_label_depth + TEXT_PADDING)
            canvas.text(
                label.u,
                regions_inner + sign * (level_offset + label.extent.dv / 2),
                label.text,
                Direction.U,
                rotation=config.region_label_angle,
                name="block-label",
            )

        bar_size = self._color_bar_size(heatmap.legend_title)
        box_inner = label_inner
        box_outer = label_inner + sign * side.depth
        if heatmap.side == self.group_legend_side:
            # The legend of the group colors takes the outer end of the column, the color scale the rest
            legend_extent = self.group_legend_extent
            self.canvas.text(
                style.length - TEXT_PADDING - self.color_bar_du + legend_extent.du / 2,
                box_outer - sign * legend_extent.dv / 2,
                self.group_legend,
                self.canvas.screen_horizontal,
                align="left",
                name="group-legend",
            )
            box_outer -= sign * (legend_extent.dv + TEXT_PADDING)
        self._draw_color_bar(
            heatmap,
            Box(
                style.length - TEXT_PADDING - bar_size.du,
                min(box_inner, box_outer),
                style.length - TEXT_PADDING,
                max(box_inner, box_outer),
            ),
        )

    def _highlight_color(self, heatmap: _Heatmap) -> str:
        return (
            self.style.highlight_color
            if heatmap.is_ptm
            else self.config.cleavage_highlight_color
        )

    def _draw_leader(
        self, track, heatmap, site, u, edge, label_inner, label_start, color
    ) -> None:
        sign = heatmap.sign
        stem = min(LEADER_STEM, abs(label_inner - edge) / 4)
        if heatmap.is_ptm:
            anchor = track.u_of(site.position)
            self.canvas.polyline(
                [
                    (anchor, edge),
                    (anchor, edge + sign * stem),
                    (u, label_inner - sign * stem),
                    (u, label_start),
                ],
                color=color,
                name="leader-line",
            )
            return
        start, end = track.u_after(site.first), track.u_after(site.last)
        if site.start != site.end:
            # A range of cleavage sites is drawn as a wedge from all of its positions
            self.canvas.polygon(
                [(start, edge), (end, edge), (u, label_inner - sign * stem)],
                fill=color,
                line_color=color,
                name="cleavage-range",
            )
        anchor = (start + end) / 2
        self.canvas.polyline(
            [
                (anchor, edge),
                (anchor, edge + sign * stem),
                (u, label_inner - sign * stem),
                (u, label_start),
            ],
            color=color,
            name="leader-line",
        )

    def _draw_group_label(self, group: GroupStyle, v0: float, v1: float) -> None:
        self.canvas.rect(
            _box(0, v0, self.group_du, v1), fill=group.color, name="group-cell"
        )
        self.canvas.text(
            self.group_du / 2,
            (v0 + v1) / 2,
            group.name,
            Direction.U,
            color=readable_text_color(group.color),
            name="group-label",
        )

    # Color scales

    def _right_column_depth(self, heatmap: _Heatmap) -> float:
        """The depth needed next to the heatmap for its color scale and, possibly, the legend of the group colors."""
        depth = self._color_bar_size(heatmap.legend_title).dv
        if heatmap.side == self.group_legend_side:
            depth += self.group_legend_extent.dv + TEXT_PADDING
        return depth

    def _color_bar_size(self, title: str) -> TextExtent:
        """The room a color scale with its labels and title takes up."""
        canvas = self.canvas
        tick = canvas.text_extent("100%", canvas.screen_horizontal)
        title_extent = canvas.text_extent(title, canvas.screen_horizontal)
        if canvas.horizontal:
            # Title on top, the bar below it running along v and the tick labels next to the bar
            du = max(title_extent.du, COLOR_BAR_THICKNESS + TEXT_PADDING + tick.du)
            dv = title_extent.dv + TEXT_PADDING + tick.dv + COLOR_BAR_MIN_LENGTH
        else:
            # The bar running along v, the tick labels below it and the title below them
            du = (
                COLOR_BAR_THICKNESS
                + TEXT_PADDING
                + tick.du
                + TEXT_PADDING
                + title_extent.du
            )
            dv = max(title_extent.dv, COLOR_BAR_MIN_LENGTH + tick.dv)
        return TextExtent(du, dv)

    def _draw_color_bar(self, heatmap: _Heatmap, box: Box) -> None:
        canvas = self.canvas
        tick = canvas.text_extent("100%", canvas.screen_horizontal)
        title = heatmap.legend_title
        title_extent = canvas.text_extent(title, canvas.screen_horizontal)
        if canvas.horizontal:
            free = box.v1 - box.v0 - title_extent.dv - TEXT_PADDING - tick.dv
            length = min(COLOR_BAR_MAX_LENGTH, free)
            top = (box.v0 + box.v1) / 2 + (
                length + tick.dv + TEXT_PADDING + title_extent.dv
            ) / 2
            canvas.text(
                box.u0 + title_extent.du / 2,
                top - title_extent.dv / 2,
                title,
                canvas.screen_horizontal,
                name="color-bar-title",
            )
            bar_end = top - title_extent.dv - TEXT_PADDING - tick.dv / 2
            bar_start = bar_end - length
            bar_u0 = box.u0
            tick_u = box.u0 + COLOR_BAR_THICKNESS + TEXT_PADDING
        else:
            free = box.v1 - box.v0 - tick.dv
            length = min(COLOR_BAR_MAX_LENGTH, free)
            bar_start = (box.v0 + box.v1) / 2 - length / 2
            bar_end = bar_start + length
            bar_u0 = box.u0
            tick_u = box.u0 + COLOR_BAR_THICKNESS + TEXT_PADDING
            canvas.text(
                tick_u + tick.du + TEXT_PADDING + title_extent.du / 2,
                (bar_start + bar_end) / 2,
                title,
                canvas.screen_horizontal,
                name="color-bar-title",
            )
        step = length / COLOR_BAR_STEPS
        for i in range(COLOR_BAR_STEPS):
            canvas.rect(
                Box(
                    bar_u0,
                    bar_start + i * step,
                    bar_u0 + COLOR_BAR_THICKNESS,
                    bar_start + (i + 1) * step + 0.5,
                ),
                fill=interpolate(heatmap.scale, (i + 0.5) / COLOR_BAR_STEPS),
                name="color-bar",
            )
        for value in SCALE_TICKS:
            text = f"{value:.0%}"
            extent = canvas.text_extent(text, canvas.screen_horizontal)
            canvas.text(
                tick_u + extent.du / 2,
                bar_start + value * length,
                text,
                canvas.screen_horizontal,
                name="color-bar-label",
            )


def _box(u0: float, v0: float, u1: float, v1: float) -> Box:
    return Box(min(u0, u1), min(v0, v1), max(u0, u1), max(v0, v1))
