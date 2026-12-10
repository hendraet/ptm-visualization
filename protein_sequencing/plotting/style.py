"""Configuration of the plots."""

from dataclasses import dataclass, field
from enum import Enum

from protein_sequencing.preprocessing.result import ModificationSite


class Orientation(str, Enum):
    HORIZONTAL = "horizontal"
    VERTICAL = "vertical"


class Side(Enum):
    """The two sides of the sequence: A is above it (horizontal) or right of it (vertical), B the opposite."""

    A = 1
    B = -1

    @property
    def other(self) -> "Side":
        return Side.B if self == Side.A else Side.A


@dataclass(frozen=True)
class ModificationStyle:
    """How a modification type is shown. `amino_acids` restricts it to these residues (empty: all residues),
    `side` is where the overview and bar plot draw it."""

    name: str
    color: str
    amino_acids: tuple[str, ...] = ()
    side: Side = Side.A

    def includes(self, amino_acid: str) -> bool:
        return not self.amino_acids or amino_acid in self.amino_acids


@dataclass(frozen=True)
class PlotStyle:
    """Settings shared by all plots.

    `length` is the size of the figure along the sequence and `depth` across it, both in pixels; in vertical
    orientation the figure is `depth` wide and `length` high. `modifications` maps the modification types of the
    preprocessing result (e.g. "Phospho") to how they are shown; other types are not plotted.
    """

    modifications: dict[str, ModificationStyle]
    length: float = 1200
    depth: float = 1000
    orientation: Orientation = Orientation.HORIZONTAL
    font_family: str = "Arial"
    font_size: float = 12
    # Thickness of the sequence, defaults to two lines of text so that region names fit
    sequence_thickness: float | None = None
    exon_gap: float = 10
    region_colors: dict[str, str] = field(
        default_factory=lambda: {"A": "white", "B": "lightgrey"}
    )
    legend_title: str = "PTMs"
    # Modifications whose label gets a background, written like "Phospho(S)@61"
    highlighted_modifications: tuple[str, ...] = ()
    highlight_color: str = "#cfcfcf"

    def __post_init__(self):
        if self.length <= 0 or self.depth <= 0:
            raise ValueError("The figure size has to be positive.")
        if self.font_size <= 0:
            raise ValueError("The font size has to be positive.")

    @property
    def track_thickness(self) -> float:
        if self.sequence_thickness is not None:
            return self.sequence_thickness
        return 2 * self.font_size

    def style_of(self, site: ModificationSite) -> ModificationStyle | None:
        """How a modification site is drawn, or None if it is not plotted."""
        style = self.modifications.get(site.modification)
        if style is None or not style.includes(site.amino_acid):
            return None
        return style

    def is_highlighted(self, site: ModificationSite) -> bool:
        return (
            f"{site.modification}({site.amino_acid})@{site.position.position}"
            in self.highlighted_modifications
        )


@dataclass(frozen=True)
class GroupStyle:
    """A group of samples as shown in the details plot: `members` are the groups of the preprocessing result that
    are merged into it."""

    name: str
    members: tuple[str, ...]
    color: str


@dataclass(frozen=True)
class GroupLegend:
    """A legend of the colors of the groups, e.g. which color stands for which subtype when the groups are cell
    lines. `entries` holds (name, color) pairs in the order they are listed."""

    title: str
    entries: tuple[tuple[str, str], ...]


@dataclass(frozen=True)
class OverviewConfig:
    # Distance between the sequence and the closest labels
    min_line_length: float = 20


@dataclass(frozen=True)
class BarConfig:
    """`groups` selects the groups of the result (in this order); None shows all of them.
    `bar_width` is the width of a bar relative to the space available per site. With `invert_side_b`, the bars below
    the sequence grow towards it, so that both sides read like ordinary bar charts.
    `group_colors` maps groups to the color of their name and their bars (other groups: black names, bars in the color
    of the modification type); `group_legend` explains these colors next to the legend of the modification types.
    """

    groups: tuple[str, ...] | None = None
    bar_width: float = 0.8
    invert_side_b: bool = True
    group_colors: dict[str, str] = field(default_factory=dict)
    group_legend: GroupLegend | None = None


# Colors for groups without a configured color, the qualitative "Set1" palette
DEFAULT_GROUP_COLORS = (
    "#E41A1C",
    "#377EB8",
    "#4DAF4A",
    "#984EA3",
    "#FF7F00",
    "#FFFF33",
    "#A65628",
    "#F781BF",
    "#999999",
)


@dataclass(frozen=True)
class ColorScale:
    low: str
    mid: str
    high: str

    def as_plotly(self) -> list[list]:
        return [[0.0, self.low], [0.5, self.mid], [1.0, self.high]]


@dataclass(frozen=True)
class DetailsConfig:
    """`groups` defines the rows of the heatmaps; None shows every group of the result with a default color.
    Modification sites are shown if they were detected in at least `modification_threshold` samples.
    """

    groups: tuple[GroupStyle, ...] | None = None
    modification_threshold: int = 1
    ptm_side: Side = Side.A
    ptm_scale: ColorScale = ColorScale("#B35806", "#F5F5F5", "#01665E")
    cleavage_scale: ColorScale = ColorScale("#B35806", "#F7F7F7", "#542788")
    ptm_legend_title: str = "PTM<br>Frequency"
    cleavage_legend_title: str = "Proteolytic<br>Cleavage<br>Frequency"
    cleavage_label_color: str = "#333333"
    highlighted_cleavages: tuple[str, ...] = ()
    cleavage_highlight_color: str = "#ff0000"
    # Length of the box in the color of the modification type next to every PTM column
    ptm_marker_length: float = 25
    # Angle by which the region labels next to the heatmaps are turned
    region_label_angle: float = 0
    # Explains the colors of the groups next to the legend of the modification types
    group_legend: GroupLegend | None = None
