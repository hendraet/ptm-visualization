"""Building blocks shared by the plots."""

from dataclasses import dataclass, field

import plotly.graph_objects as go

from protein_sequencing.plotting.canvas import Box, Canvas, PlotTooSmallError
from protein_sequencing.plotting.sequence_track import SequenceTrack, terminus_extent
from protein_sequencing.plotting.style import GroupLegend, PlotStyle
from protein_sequencing.preprocessing.result import (
    ModificationSite,
    PreprocessingResult,
)
from protein_sequencing.protein import Protein
from protein_sequencing.regions import RegionSpan

UNPLOTTED_MODIFICATIONS_WARNING = (
    "More modifications were detected than are present in the settings. Only the modifications present in the "
    'modification settings are shown in the plot. You can see the additional modifications in the "Tables" section.'
)


@dataclass
class PlotResult:
    """A finished plot, the warnings that came up while creating it, the modification sites it shows and the groups
    of samples it shows them for (in the order they are drawn, empty for the overview plot).
    """

    figure: go.Figure
    warnings: list[str] = field(default_factory=list)
    plotted_sites: list[ModificationSite] = field(default_factory=list)
    shown_groups: list[str] = field(default_factory=list)


def plottable_sites(
    result: PreprocessingResult, style: PlotStyle
) -> tuple[list[ModificationSite], list[str]]:
    """The modification sites the settings select for plotting, and a warning if some types are not plotted."""
    sites = [
        site for site in result.modification_sites if style.style_of(site) is not None
    ]
    warnings = []
    if any(
        site.modification not in style.modifications
        for site in result.modification_sites
    ):
        warnings.append(UNPLOTTED_MODIFICATIONS_WARNING)
    return sites, warnings


def legend_text(
    sites: list[ModificationSite],
    style: PlotStyle,
    group_legend: GroupLegend | None = None,
) -> str | None:
    """Title and colored names of the modification types of the sites, in the order of the settings, followed by the
    legend of the group colors, if any."""
    shown_types = {site.modification for site in sites}
    entries = {}
    for modification, modification_style in style.modifications.items():
        if modification in shown_types:
            entries.setdefault(modification_style.name, modification_style.color)
    sections = []
    if entries:
        sections.append(_legend_section(style.legend_title, list(entries.items())))
    group_section = group_legend_text(group_legend)
    if group_section:
        sections.append(group_section)
    if not sections:
        return None
    # An empty line separates the sections
    return "<br><br>".join(sections)


def group_legend_text(group_legend: GroupLegend | None) -> str | None:
    """Title and colored names of the legend of the group colors."""
    if group_legend is None or not group_legend.entries:
        return None
    return _legend_section(group_legend.title, list(group_legend.entries))


def _legend_section(title: str, entries: list[tuple[str, str]]) -> str:
    lines = [f"<b>{title}</b>"] + [
        f'<span style="color:{color}">{name}</span>' for name, color in entries
    ]
    return "<br>".join(lines)


def draw_legend(canvas: Canvas, text: str, u0: float, v: float) -> Box:
    """Draw the legend with its start (along u) at u0, centered at v."""
    extent = canvas.text_extent(text, canvas.screen_horizontal)
    return canvas.text(
        u0 + extent.du / 2,
        v,
        text,
        canvas.screen_horizontal,
        align="left",
        name="legend",
    )


def make_track(
    canvas: Canvas,
    protein: Protein,
    spans: list[RegionSpan],
    style: PlotStyle,
    u0: float,
    u1: float,
    v: float,
) -> SequenceTrack:
    """A sequence track between u0 and u1 that leaves room for the terminus labels on both sides."""
    room = terminus_extent(protein, canvas)
    track = SequenceTrack(
        protein=protein,
        spans=spans,
        u0=u0 + room,
        u1=u1 - room,
        v=v,
        thickness=style.track_thickness,
        exon_gap=style.exon_gap,
    )
    if track.residue_width <= 0:
        raise PlotTooSmallError("There is no room left for the protein sequence.")
    return track
