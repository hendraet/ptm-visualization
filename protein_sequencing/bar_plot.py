"""Module to create bar plots for protein sequences"""

from collections import defaultdict

import logging
import pandas as pd
import plotly.graph_objects as go

from protein_sequencing.plotter import Plotter

# Number of metadata rows (modification type, label, isoform) preceding the per-sample rows in the
# modification file written by data_preprocessing.preprocessor_helper.write_results.
MOD_FILE_HEADER_ROWS = 3
# Space between the percentage tick labels and the rotated group label left of them.
GROUP_LABEL_GAP = 4
# Leader lines from a PTM site to its label are drawn as elbows: a stem leaving the sequence, a segment running
# parallel to the sequence at a per-line distance ("level") and a final stem up to the label. These constants control
# the distance of the lowest level from the sequence, the spacing between levels and the space between the highest
# level and the label stems.
LINE_STEM_BASE = 4
LINE_LEVEL_SPACING = 3
LINE_TOP_MARGIN = 8
# The leader lines may take at most this fraction of the figure height (perpendicular to the sequence); if more levels
# are needed, the level spacing is reduced accordingly.
MAX_LINE_AREA_FRACTION = 0.25


class BarPlotter(Plotter):
    """Class to create bar plots for protein sequences."""

    def __init__(self, config, plot_config, input_file, output_path):
        super().__init__(config, plot_config)

        self.input_file = input_file
        self.output_path = output_path
        # calculate exons and central sequence boundaries
        self._create_plot(
            input_file=self.input_file,
            present_modifications=None,
            groups_missing="A",
            out_dir=self.output_path,
        )

    def get_bar_positions(
        self,
        modification_sights_all_a: dict[int, list[tuple[int, str, str]]],
        modification_sights_all_b: dict[int, list[tuple[int, str, str]]],
    ):
        """Get positions for bar plot."""
        positions_a = []
        positions_b = []
        for aa_position in modification_sights_all_a.keys():
            for _ in modification_sights_all_a[aa_position]:
                positions_a.append(aa_position)
        for aa_position in modification_sights_all_b.keys():
            for _ in modification_sights_all_b[aa_position]:
                positions_b.append(aa_position)

        return positions_a, positions_b

    def get_line_endpoints(
        self, aa_position: int, isoform: str, slot: int, bar_width: int
    ) -> tuple[float, float]:
        """Coordinates along the sequence axis where the leader line of a site leaves the sequence (source) and where
        it meets the bar slot of the site (target)."""
        position = self.get_position_with_offset(aa_position, isoform)
        if self.FIGURE_ORIENTATION == 0:
            source = position * self.PIXELS_PER_AA + self.SEQUENCE_OFFSET
            target = self.get_width() - (slot * bar_width + bar_width // 2)
        else:
            source = self.get_height() - (
                position * self.PIXELS_PER_AA + self.SEQUENCE_OFFSET
            )
            target = slot * bar_width + bar_width // 2
        source = self.offset_line_for_exon(
            source, aa_position, self.FIGURE_ORIENTATION, isoform
        )
        return source, target

    @staticmethod
    def assign_line_levels(lines: list[tuple[object, float, float]]) -> dict:
        """Assign each leader line a level, i.e. the distance from the sequence at which it runs parallel to it.

        `lines` holds (key, source, target) tuples, source and target being coordinates along the sequence axis. Since
        sources and targets are ordered the same way, two lines can only cross if they run in the same direction and
        their spans overlap. For lines running towards smaller coordinates, the one starting further out has to run
        further away from the sequence (otherwise its parallel segment crosses the other one's stem), and vice versa
        for lines running towards larger coordinates. Levels are assigned as longest chains of such overlaps, so that
        as few levels as possible are used. Lines that go straight up get level 0.
        """
        levels = {}
        ordered = sorted(lines, key=lambda line: (line[1], line[2]))

        decreasing = [line for line in ordered if line[2] < line[1]]
        for i, (key, source, target) in enumerate(decreasing):
            overlapping = [
                levels[other_key]
                for other_key, other_source, _ in decreasing[:i]
                if other_source >= target
            ]
            levels[key] = max(overlapping) + 1 if overlapping else 0

        increasing = [line for line in ordered if line[2] > line[1]][::-1]
        for i, (key, source, target) in enumerate(increasing):
            overlapping = [
                levels[other_key]
                for other_key, other_source, _ in increasing[:i]
                if other_source <= target
            ]
            levels[key] = max(overlapping) + 1 if overlapping else 0

        for key, source, target in ordered:
            levels.setdefault(key, 0)
        return levels

    def get_line_levels(
        self,
        modification_sites_all: dict[int, list[tuple[str, str, str, str]]],
        modification_sites_relevant: dict[int, list[tuple[str, str, str, str]]],
        bar_width: int,
    ) -> dict:
        """Levels of all leader lines drawn for one group, keyed by aa position and modification site."""
        lines = []
        slot = 0
        # same iteration order as add_bar_plot, so that the slots match the bar positions
        for aa_position in sorted(modification_sites_all.keys(), reverse=True):
            for modification_site in modification_sites_all[aa_position]:
                if modification_site in modification_sites_relevant[aa_position]:
                    source, target = self.get_line_endpoints(
                        aa_position, modification_site[3], slot, bar_width
                    )
                    lines.append(((aa_position, modification_site), source, target))
                slot += 1
        return self.assign_line_levels(lines)

    def get_line_level_spacing(self, max_level: int) -> float:
        """Spacing between line levels, reduced if the lines would take up too much space otherwise."""
        if max_level == 0:
            return LINE_LEVEL_SPACING
        max_line_area = (
            self.get_height() * MAX_LINE_AREA_FRACTION
            - LINE_STEM_BASE
            - LINE_TOP_MARGIN
        )
        return max(1, min(LINE_LEVEL_SPACING, max_line_area / max_level))

    def get_tick_label_space(self) -> int:
        """Width taken up left of the bars by the percentage tick labels of the y-axis."""
        return self.get_label_length("100%") + 5

    def get_bar_plot_width(self, group_size_a: int, group_size_b: int) -> int:
        """Get width of bar plot."""
        legend_height = self.get_label_height() * (
            max(
                value.count("<br>") + 1
                for value in self.plot_config.BAR_GROUPS.values()
            )
        )
        if self.FIGURE_ORIENTATION == 0:
            legend_height += self.get_tick_label_space() + GROUP_LABEL_GAP
            # TODO: can run into division by zero
            bar_width = (self.get_width() - legend_height) // max(
                group_size_a, group_size_b
            )
            bar_plot_width = bar_width * max(group_size_a, group_size_b)
        else:
            legend_height += self.get_label_height()
            bar_width = (self.get_height() - legend_height) // max(
                group_size_a, group_size_b
            )
            bar_plot_width = bar_width * max(group_size_a, group_size_b)
        return bar_plot_width

    def add_bar_plot(
        self,
        fig: go.Figure,
        above: str,
        modification_sites_all: dict[int, list[tuple[int, str, str, str]]],
        modification_sites_relevant: dict[int, list[tuple[int, str, str, str]]],
        df,
        group_positions: list,
        bar_plot_width: int,
        label_plot_height: int,
        line_levels: dict,
        line_level_spacing: float,
    ) -> go.Figure:
        """Add bar plot to sequence plot."""
        # TODO: when plotting complex figures, most time is spent in this function (not even sub-functions)
        group_direction = 1 if above == "A" else -1
        bar_width = bar_plot_width // len(group_positions)
        assert (
            bar_width >= self.FONT_SIZE
        ), f"Too many bars to plot! Bar width: {bar_width} < FONT_SIZE: {self.FONT_SIZE}."
        bar_plot_margin = self.FONT_SIZE

        modifications_visited = 0
        relevant_groups = [
            g
            for g in self.plot_config.BAR_GROUPS.keys()
            if g in df["Group"].dropna().unique()
        ]
        bar_percentages = {group: [] for group in relevant_groups}

        for aa_position in sorted(modification_sites_all.keys(), reverse=True):
            for modification_site in modification_sites_all[aa_position]:
                if modification_site not in modification_sites_relevant[aa_position]:
                    for group in relevant_groups:
                        bar_percentages[group].append(0)
                    modifications_visited += 1
                    continue
                label, modification_type, _, isoform = modification_site
                source, target = self.get_line_endpoints(
                    aa_position, isoform, modifications_visited, bar_width
                )
                # distance from the sequence at which the line runs parallel to it, see assign_line_levels
                line_offset = (
                    LINE_STEM_BASE
                    + line_levels[(aa_position, modification_site)] * line_level_spacing
                )
                if self.FIGURE_ORIENTATION == 0:
                    # x positions for protein sequence and bar plot
                    x_0_line, x_1_line = source, target
                    y_0_line = (
                        self.SEQUENCE_BOUNDARIES["y1"]
                        if above == "A"
                        else self.SEQUENCE_BOUNDARIES["y0"]
                    )
                    y_1_line = y_0_line + group_direction * line_offset
                    y_2_line = y_1_line
                    y_3_line = (
                        y_0_line
                        + label_plot_height * group_direction
                        - (self.get_label_length(label) + 10) * group_direction
                    )
                    y_label = (
                        y_3_line
                        + (self.get_label_length(label) // 2 + 5) * group_direction
                    )
                    y_bar = (
                        y_3_line + (self.get_label_length(label) + 5) * group_direction
                    )

                    # plot line with label
                    self.plot_line_with_label_horizontal(
                        fig,
                        x_0_line,
                        x_1_line,
                        y_0_line,
                        y_1_line,
                        y_2_line,
                        y_3_line,
                        y_label,
                        self.MODIFICATIONS[modification_type][1],
                        label,
                        modification_type,
                    )

                    space_above_sequence = (
                        self.get_height() - y_0_line if above == "A" else y_0_line
                    )
                    space_per_group = (space_above_sequence - label_plot_height) // (
                        len(df["Group"].unique()) - 1
                    )
                    max_bar_height = space_per_group - 2 * bar_plot_margin

                    # plot bars
                    for i, group in enumerate(relevant_groups):
                        modification_column = [
                            col
                            for col in df.columns
                            if col not in ["ID", "Group"] and df[col].iloc[1] == label
                        ]
                        bar_df = df[["ID", "Group"] + modification_column]
                        bar_df = bar_df[bar_df["Group"] == group]
                        values = bar_df.iloc[:, 2].astype(int)
                        percentage = values.mean()
                        bar_percentages[group].append(percentage)

                        height = max_bar_height * percentage
                        x0 = x_1_line - bar_width // 2 * self.plot_config.BAR_WIDTH
                        x1 = x_1_line + bar_width // 2 * self.plot_config.BAR_WIDTH
                        y0 = y_bar + (i * space_per_group + 5) * group_direction
                        y1 = y0 + height * group_direction
                        if self.plot_config.INVERT_AXIS_GROUP_B and above == "B":
                            y0 = (
                                y_bar
                                + (i * space_per_group + 5 + max_bar_height)
                                * group_direction
                            )
                            y1 = y0 - height * group_direction

                        fig.add_shape(
                            type="rect",
                            x0=x0,
                            y0=y0,
                            x1=x1,
                            y1=y1,
                            line={"color": "black", "width": 1},
                            fillcolor=self.MODIFICATIONS[modification_type][1],
                        )
                else:
                    y_0_line, y_1_line = source, target
                    x_0_line = (
                        self.SEQUENCE_BOUNDARIES["x1"]
                        if above == "A"
                        else self.SEQUENCE_BOUNDARIES["x0"]
                    )
                    x_1_line = x_0_line + group_direction * line_offset
                    x_2_line = x_1_line
                    x_3_line = (
                        x_0_line
                        + label_plot_height * group_direction
                        - (self.get_label_length(label) + 10) * group_direction
                    )
                    x_label = (
                        x_3_line
                        + (self.get_label_length(label) // 2 + 5) * group_direction
                    )
                    x_bar = (
                        x_3_line + (self.get_label_length(label) + 5) * group_direction
                    )

                    # plot line with label
                    self.plot_line_with_label_vertical(
                        fig,
                        x_0_line,
                        x_1_line,
                        x_2_line,
                        x_3_line,
                        x_label,
                        y_0_line,
                        y_1_line,
                        self.MODIFICATIONS[modification_type][1],
                        label,
                        modification_type,
                    )

                    space_above_sequence = (
                        self.get_width() - x_0_line if above == "A" else x_0_line
                    )
                    space_per_group = (space_above_sequence - label_plot_height) // (
                        len(df["Group"].unique()) - 1
                    )
                    max_bar_height = space_per_group - 2 * bar_plot_margin

                    # plot bars
                    for i, group in enumerate(relevant_groups):
                        modification_column = [
                            col
                            for col in df.columns
                            if col not in ["ID", "Group"] and df[col].iloc[1] == label
                        ]
                        bar_df = df[["ID", "Group"] + modification_column]
                        bar_df = bar_df[bar_df["Group"] == group]
                        values = bar_df.iloc[:, 2].astype(int)
                        percentage = values.mean()
                        height = max_bar_height * percentage
                        bar_percentages[group].append(percentage)
                        y0 = y_1_line - bar_width // 2 * self.plot_config.BAR_WIDTH
                        y1 = y_1_line + bar_width // 2 * self.plot_config.BAR_WIDTH
                        x0 = x_bar + (i * space_per_group + 5) * group_direction
                        x1 = x0 + height * group_direction
                        if self.plot_config.INVERT_AXIS_GROUP_B and above == "B":
                            x0 = (
                                x_bar
                                + (i * space_per_group + 5 + max_bar_height)
                                * group_direction
                            )
                            x1 = x0 - height * group_direction

                        fig.add_shape(
                            type="rect",
                            x0=x0,
                            y0=y0,
                            x1=x1,
                            y1=y1,
                            line={"color": "black", "width": 1},
                            fillcolor=self.MODIFICATIONS[modification_type][1],
                        )

                modifications_visited += 1

        max_lines = max(value.count("<br>") + 1 for value in relevant_groups)
        if self.FIGURE_ORIENTATION == 0:
            for i, group in enumerate(relevant_groups):
                y_group = y_bar + (i * space_per_group + 5) * group_direction
                x_line_start = self.get_width() - bar_plot_width
                # Left of the tick labels, with the same budget get_bar_plot_width reserved.
                fig.add_annotation(
                    x=x_line_start
                    - self.get_tick_label_space()
                    - GROUP_LABEL_GAP
                    - max_lines * self.get_label_height() / 2,
                    y=y_group + space_per_group // 2 * group_direction,
                    width=space_per_group,
                    text=group,
                    textangle=-90,
                    font={
                        "size": self.sequence_plot_font_size,
                        "family": self.FONT,
                        "color": "black",
                    },
                    showarrow=False,
                )
                for j in range(5):
                    if j == 0:
                        y_trace = y_group
                    elif j == 4:
                        y_trace = y_group + max_bar_height * group_direction
                    else:
                        y_trace = (
                            y_group + round(max_bar_height / 4, 1) * j * group_direction
                        )
                    fig.add_trace(
                        go.Scatter(
                            x=[x_line_start, x_line_start + bar_plot_width],
                            y=[y_trace, y_trace],
                            mode="lines",
                            line={"color": "lightgray", "width": 1},
                            showlegend=False,
                            hoverinfo="none",
                        )
                    )
                    # Have to check if bars are large enough to display all three tick labels
                    # on the y-axis, i.e., 0%, 50% and 100%. If bars aree too short the 50%
                    # label is left out to save space
                    has_room_for_mid_label = (
                        max_bar_height >= 3 * self.get_label_height()
                    )
                    if j % 4 == 0 or (j == 2 and has_room_for_mid_label):
                        text = str(j * 25) + "%"
                        if self.plot_config.INVERT_AXIS_GROUP_B and above == "B":
                            text = str(100 - j * 25) + "%"
                        fig.add_annotation(
                            x=x_line_start - self.get_label_length(text) // 2 - 5,
                            y=y_trace,
                            text=text,
                            font={
                                "size": self.sequence_plot_font_size,
                                "family": self.FONT,
                                "color": "black",
                            },
                            showarrow=False,
                        )
        else:
            for i, group in enumerate(relevant_groups):
                x_group = x_bar + (i * space_per_group + 5) * group_direction
                y_line_start = bar_plot_width
                fig.add_annotation(
                    x=x_group + space_per_group // 2 * group_direction,
                    y=y_line_start
                    + self.get_label_height()
                    + max_lines * self.get_label_height()
                    - 5,
                    text=group,
                    font={
                        "size": self.sequence_plot_font_size,
                        "family": self.FONT,
                        "color": "black",
                    },
                    showarrow=False,
                )
                for j in range(5):
                    if j == 0:
                        x_trace = x_group
                    elif j == 4:
                        x_trace = x_group + max_bar_height * group_direction
                    else:
                        x_trace = (
                            x_group + round(max_bar_height / 4, 1) * j * group_direction
                        )
                    fig.add_trace(
                        go.Scatter(
                            x=[x_trace, x_trace],
                            y=[y_line_start, 0],
                            mode="lines",
                            line={"color": "lightgray", "width": 1},
                            showlegend=False,
                            hoverinfo="none",
                        )
                    )
                    if j % 2 == 0:
                        text = str(j * 25) + "%"
                        if self.plot_config.INVERT_AXIS_GROUP_B and above == "B":
                            text = str(100 - j * 25) + "%"
                        if j == 0:
                            x_pos = (
                                x_trace - self.get_label_length(text) // 2
                                if above == "B"
                                else x_trace + self.get_label_length(text) // 2
                            )
                        elif j == 4:
                            x_pos = (
                                x_trace + self.get_label_length(text) // 2
                                if above == "B"
                                else x_trace - self.get_label_length(text) // 2
                            )
                        else:
                            x_pos = x_trace
                        fig.add_annotation(
                            x=x_pos,
                            y=y_line_start + 5,
                            text=text,
                            font={
                                "size": self.sequence_plot_font_size,
                                "family": self.FONT,
                                "color": "black",
                            },
                            showarrow=False,
                        )

        return fig

    def plot_line_with_label_horizontal(
        self,
        fig,
        x_0,
        x_1,
        y_0,
        y_1,
        y_2,
        y_3,
        y_label,
        color,
        label,
        modification_type,
    ):
        """Plot single line with label in horizontal orientation."""
        fig.add_trace(
            go.Scatter(
                x=[x_0, x_0, x_1, x_1],
                y=[y_0, y_1, y_2, y_3],
                mode="lines",
                line={"color": color, "width": 1},
                showlegend=False,
                hoverinfo="none",
            )
        )
        fig.add_annotation(
            x=x_1,
            y=y_label,
            text=label,
            showarrow=False,
            textangle=-90,
            font={
                "family": self.FONT,
                "size": self.sequence_plot_font_size,
                "color": color,
            },
        )
        if f"{modification_type}({label[0]})@{label[1:]}" in self.PTMS_TO_HIGHLIGHT:
            fig.add_shape(
                type="rect",
                x0=x_1 - self.get_label_height() // 2 - 1,
                x1=x_1 + self.get_label_height() // 2 + 1,
                y0=y_label - self.get_label_length(label) // 2 - 3,
                y1=y_label + self.get_label_length(label) // 2 + 3,
                line={"width": 0},
                fillcolor=self.PTM_HIGHLIGHT_LABEL_COLOR,
                showlegend=False,
            )
        return fig

    def plot_line_with_label_vertical(
        self,
        fig,
        x_0,
        x_1,
        x_2,
        x_3,
        x_label,
        y_0,
        y_1,
        color,
        label,
        modification_type,
    ):
        """Plot single line with label in vertical orientation."""
        fig.add_trace(
            go.Scatter(
                x=[x_0, x_1, x_2, x_3],
                y=[y_0, y_0, y_1, y_1],
                mode="lines",
                line={"color": color, "width": 1},
                showlegend=False,
                hoverinfo="none",
            )
        )
        fig.add_annotation(
            x=x_label,
            y=y_1,
            text=label,
            showarrow=False,
            font={
                "family": self.FONT,
                "size": self.sequence_plot_font_size,
                "color": color,
            },
        )
        if f"{modification_type}({label[0]})@{label[1:]}" in self.PTMS_TO_HIGHLIGHT:
            fig.add_shape(
                type="rect",
                x0=x_label - self.get_label_length(label) // 2 - 3,
                x1=x_label + self.get_label_length(label) // 2 + 3,
                y0=y_1 - self.get_label_height() // 2 - 1,
                y1=y_1 + self.get_label_height() // 2 + 1,
                line={"width": 0},
                fillcolor=self.PTM_HIGHLIGHT_LABEL_COLOR,
                showlegend=False,
            )
        return fig

    def filter_relevant_modification_sites(self, helper_file: str):
        """Filter relevant modification sites from input file based on user defined filters."""
        df = pd.read_csv(helper_file, dtype={"ID": str, "Group": str})

        # only keep first two columns and columns that are in MODIFICATIONS
        columns_to_keep = list(self.INCLUDED_MODIFICATIONS.keys())
        df = df[
            [
                col
                for col in df.columns
                if df[col][0] in columns_to_keep or col in ["ID", "Group"]
            ]
        ]

        # create dict for all modification sights
        all_modification_sites = defaultdict(list)
        for column in df.columns:
            if column in ["ID", "Group"]:
                continue
            column_modification = df[column][0]
            column_label = df[column][1][0]
            if column_modification not in self.plot_config.MODIFICATIONS_GROUP:
                continue
            if self.INCLUDED_MODIFICATIONS.get(column_modification):
                if column_label not in self.INCLUDED_MODIFICATIONS[column_modification]:
                    continue
                if column_label == "R" and column_modification == "Deamidated":
                    column_modification = "Citrullination"
            isoform = df[column][2]
            all_modification_sites[int(df[column][1][1:])].append(
                (
                    df[column][1],
                    column_modification,
                    self.plot_config.MODIFICATIONS_GROUP[column_modification],
                    isoform,
                )
            )

        # remove rows where groups is not in self.plot_config.BAR_GROUPS
        # the first three rows hold the modification type, label and isoform, not sample data
        header_rows = df.iloc[:MOD_FILE_HEADER_ROWS, :]
        df = df[df["Group"].isin(self.plot_config.BAR_GROUPS.keys())]
        df = pd.concat([header_rows, df], ignore_index=True)

        # filter out columns that have no modifications observed for relevant groups
        data_to_filter = df.iloc[MOD_FILE_HEADER_ROWS:, 2:]
        header_columns = df.iloc[:, :2]
        for col in data_to_filter.columns:
            data_to_filter[col] = data_to_filter[col].astype(int)
        if len(data_to_filter) == 0:
            logging.warning(
                "No modifications found for the specified groups and modification filters!"
            )
        df = df[[col for col in data_to_filter if data_to_filter[col].sum(axis=0) > 0]]
        df = pd.concat([header_columns, df], axis=1)

        # create new dict for modification sights
        relevant_modification_sites = defaultdict(list)
        for column in df.columns:
            if column in ["ID", "Group"]:
                continue
            column_modification = df[column][0]
            column_label = df[column][1][0]
            if column_modification not in self.plot_config.MODIFICATIONS_GROUP:
                continue
            if self.INCLUDED_MODIFICATIONS.get(column_modification):
                if column_label not in self.INCLUDED_MODIFICATIONS[column_modification]:
                    continue
                if column_label == "R" and column_modification == "Deamidated":
                    column_modification = "Citrullination"
            isoform = df[column][2]
            relevant_modification_sites[int(df[column][1][1:])].append(
                (
                    df[column][1],
                    column_modification,
                    self.plot_config.MODIFICATIONS_GROUP[column_modification],
                    isoform,
                )
            )
        return all_modification_sites, relevant_modification_sites, df

    def get_relevant_mod_types(
        self, relevant_positions: dict[int, list[tuple[int, str, str, str]]]
    ) -> set[str]:
        """Get relevant modification types."""
        present_mod_types = set()
        for aa_position in relevant_positions.keys():
            for modification_sight in relevant_positions[aa_position]:
                present_mod_types.add(modification_sight[1])
        return present_mod_types

    def create_bar_plot(self):
        """Main function to create bar plot."""
        messages = []

        all_positions, relevant_positions, df = self.filter_relevant_modification_sites(
            self.plot_config.BAR_INPUT_FILE
        )
        all_mods = {
            mod[1] for location, sublist in all_positions.items() for mod in sublist
        }
        detected_modifications = self.get_modifications_from_file(
            self.plot_config.BAR_INPUT_FILE
        )
        if detected_modifications > all_mods:
            messages.append(
                {
                    "level": logging.WARNING,
                    "msg": "More modifications were detected than are present in the settings. Only the modifications "
                    "present in the modification settings are shown in the plot. You can see the additional "
                    'modifications in the "Tables" section.',
                }
            )

        above_all, below_all = self.separate_by_group(all_positions)
        above_relevant, below_relevant = self.separate_by_group(relevant_positions)
        present_mod_types = self.get_relevant_mod_types(relevant_positions)

        if len(above_relevant) == 0:
            groups_missing = "A"
            legend_positioning = "A"
        elif len(below_relevant) == 0:
            groups_missing = "B"
            legend_positioning = "B"
        else:
            groups_missing = None
            legend_positioning = "A" if self.FIGURE_ORIENTATION == 0 else "B"

        fig = self._create_plot(
            input_file=self.input_file,
            present_modifications=present_mod_types,
            groups_missing=groups_missing,
            legend_positioning=legend_positioning,
            out_dir=self.output_path,
        )

        positions_a, positions_b = self.get_bar_positions(above_all, below_all)
        group_size_a = len(positions_a)
        group_size_b = len(positions_b)
        # TODO: this code fails if both group sizes are 0
        bar_plot_width = self.get_bar_plot_width(group_size_a, group_size_b)
        highest_position = (
            positions_a[-1] if group_size_a > group_size_b else positions_b[-1]
        )
        line_levels = {
            group_label: (
                self.get_line_levels(
                    group_all,
                    group_relevant,
                    bar_plot_width // len(group_positions),
                )
                if len(group_positions) > 0
                else {}
            )
            for group_label, group_all, group_relevant, group_positions in [
                ("A", above_all, above_relevant, positions_a),
                ("B", below_all, below_relevant, positions_b),
            ]
        }
        max_level = max(
            [level for levels in line_levels.values() for level in levels.values()],
            default=0,
        )
        line_level_spacing = self.get_line_level_spacing(max_level)
        # Leader lines (up to the highest level plus the stem up to the label), label and space below the bars
        label_plot_height = (
            LINE_STEM_BASE
            + max_level * line_level_spacing
            + LINE_TOP_MARGIN
            + self.get_label_length(f"X{highest_position}")
            + 10
        )

        for group_label, group_all, group_relevant, group_positions in [
            # TODO: is this 'A' and 'B' hard_coded and should this be controlled from the outside?
            ("A", above_all, above_relevant, positions_a),
            ("B", below_all, below_relevant, positions_b),
        ]:
            if len(group_positions) == 0 or all(
                [len(mods) == 0 for site, mods in group_relevant.items()]
            ):
                logging.warning(
                    "No relevant modifications found. Plotting no bar plot %s",
                    "above" if group_label == "A" else "below",
                )
                continue

            fig = self.add_bar_plot(
                fig,
                above=group_label,
                modification_sites_all=group_all,
                modification_sites_relevant=group_relevant,
                df=df,
                group_positions=group_positions,
                bar_plot_width=bar_plot_width,
                label_plot_height=label_plot_height,
                line_levels=line_levels[group_label],
                line_level_spacing=line_level_spacing,
            )

        self.finalize_plotting(
            fig,
            self.output_path,
            save_plot=self.plot_config.SAVE_PLOT,
            show_plot=self.plot_config.SHOW_PLOT,
        )
        return fig, messages
