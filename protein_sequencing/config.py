"""Reading the settings of the plots from configuration modules like the ones in `configs/`.

A configuration module sets upper case variables, e.g. `FIGURE_WIDTH = 1200`. The general one (`configs/default_config.py`)
holds the settings shared by all plots, the plot specific ones (`configs/default_bar.py`, ...) the rest. Variables that
are missing fall back to the defaults of the dataclasses in plotting.style.
"""

import importlib
import importlib.util
from pathlib import Path
from types import ModuleType

from protein_sequencing.plotting.style import (
    BarConfig,
    ColorScale,
    DetailsConfig,
    GroupStyle,
    ModificationStyle,
    Orientation,
    OverviewConfig,
    PlotStyle,
    Side,
)
from protein_sequencing.protein import DEFAULT_MIN_EXON_LENGTH
from protein_sequencing.regions import Region


def load_module(name_or_path: str | Path) -> ModuleType:
    """Import a configuration module by its module name (configs.default_config) or file path."""
    path = Path(name_or_path)
    if path.suffix == ".py":
        spec = importlib.util.spec_from_file_location(path.stem, path)
        if spec is None or spec.loader is None:
            raise ValueError(f"Cannot load configuration file {path}")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    return importlib.import_module(str(name_or_path))


def regions_from_config(config: ModuleType) -> list[Region]:
    """The REGIONS of a configuration, given as (name, end, group, short name) tuples."""
    return [
        Region(name, int(end), group, short_name)
        for name, end, group, short_name in config.REGIONS
    ]


def plot_style(config: ModuleType, sides: dict[str, str] | None = None) -> PlotStyle:
    """The settings shared by all plots.

    `sides` maps modification types to the side ("A" or "B") they are drawn on, the MODIFICATIONS_GROUP of the plot
    configurations. Modification types missing there are drawn on side A.
    """
    sides = sides or {}
    included = getattr(config, "INCLUDED_MODIFICATIONS", {})
    modifications = {
        modification: ModificationStyle(
            name=name,
            color=color,
            amino_acids=tuple(included.get(modification, ())),
            side=Side.B if sides.get(modification) == "B" else Side.A,
        )
        for modification, (name, color) in config.MODIFICATIONS.items()
    }
    # MODIFICATIONS_GROUP restricts the types that are plotted
    if sides:
        modifications = {
            key: value for key, value in modifications.items() if key in sides
        }
    defaults = PlotStyle(modifications={})
    font_size = getattr(config, "FONT_SIZE", defaults.font_size)
    return PlotStyle(
        modifications=modifications,
        length=getattr(config, "FIGURE_WIDTH", defaults.length),
        depth=getattr(config, "FIGURE_HEIGHT", defaults.depth),
        orientation=(
            Orientation.VERTICAL
            if getattr(config, "FIGURE_ORIENTATION", 0) == 1
            else Orientation.HORIZONTAL
        ),
        font_family=getattr(config, "FONT", defaults.font_family),
        font_size=getattr(config, "SEQUENCE_PLOT_FONT_SIZE", font_size),
        sequence_thickness=getattr(config, "SEQUENCE_PLOT_HEIGHT", None),
        exon_gap=getattr(config, "EXONS_GAP", defaults.exon_gap),
        region_colors=dict(
            getattr(config, "SEQUENCE_REGION_COLORS", defaults.region_colors)
        ),
        legend_title=getattr(
            config, "MODIFICATION_LEGEND_TITLE", defaults.legend_title
        ),
        highlighted_modifications=tuple(getattr(config, "PTMS_TO_HIGHLIGHT", ())),
        highlight_color=getattr(
            config, "PTM_HIGHLIGHT_LABEL_COLOR", defaults.highlight_color
        ),
    )


def min_exon_length(config: ModuleType) -> int:
    return getattr(config, "MIN_EXON_LENGTH", DEFAULT_MIN_EXON_LENGTH)


def overview_config(plot_config: ModuleType) -> OverviewConfig:
    return OverviewConfig(
        min_line_length=getattr(
            plot_config, "SEQUENCE_MIN_LINE_LENGTH", OverviewConfig().min_line_length
        )
    )


def bar_config(plot_config: ModuleType) -> BarConfig:
    defaults = BarConfig()
    groups = getattr(plot_config, "BAR_GROUPS", None)
    return BarConfig(
        groups=tuple(groups) if groups else None,
        bar_width=getattr(plot_config, "BAR_WIDTH", defaults.bar_width),
        invert_side_b=getattr(
            plot_config, "INVERT_AXIS_GROUP_B", defaults.invert_side_b
        ),
    )


def details_config(plot_config: ModuleType) -> DetailsConfig:
    defaults = DetailsConfig()
    groups = getattr(plot_config, "GROUPS", None)
    ptm_side = Side.A
    input_files = getattr(plot_config, "INPUT_FILES", {})
    for side, (kind, _) in input_files.items():
        if kind == "PTM":
            ptm_side = Side.B if side == "B" else Side.A

    def scale(prefix: str, default: ColorScale) -> ColorScale:
        return ColorScale(
            getattr(plot_config, f"{prefix}_SCALE_COLOR_LOW", default.low),
            getattr(plot_config, f"{prefix}_SCALE_COLOR_MID", default.mid),
            getattr(plot_config, f"{prefix}_SCALE_COLOR_HIGH", default.high),
        )

    return DetailsConfig(
        groups=(
            tuple(
                GroupStyle(name, tuple(members), color)
                for name, (members, color) in groups.items()
            )
            if groups
            else None
        ),
        modification_threshold=getattr(
            plot_config, "MODIFICATION_THRESHOLD", defaults.modification_threshold
        ),
        ptm_side=ptm_side,
        ptm_scale=scale("PTM", defaults.ptm_scale),
        cleavage_scale=scale("CLEAVAGE", defaults.cleavage_scale),
        ptm_legend_title=getattr(
            plot_config, "PTM_LEGEND_TITLE", defaults.ptm_legend_title
        ),
        cleavage_legend_title=getattr(
            plot_config, "CLEAVAGE_LEGEND_TITLE", defaults.cleavage_legend_title
        ),
        cleavage_label_color=getattr(
            plot_config, "CLEAVAGE_LABEL_COLOR", defaults.cleavage_label_color
        ),
        highlighted_cleavages=tuple(getattr(plot_config, "CLEAVAGES_TO_HIGHLIGHT", ())),
        cleavage_highlight_color=getattr(
            plot_config, "CLEAVAGE_HIGHLIGHT_COLOR", defaults.cleavage_highlight_color
        ),
        ptm_marker_length=getattr(
            plot_config, "PTM_RECT_LENGTH", defaults.ptm_marker_length
        ),
        region_label_angle=getattr(
            plot_config, "REGION_LABEL_ANGLE_GROUPS", defaults.region_label_angle
        ),
    )
