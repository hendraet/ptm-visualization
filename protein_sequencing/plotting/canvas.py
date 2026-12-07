"""A drawing surface that hides the orientation of the plot.

All plots are laid out in a logical frame: `u` runs along the sequence (from 0 to `style.length`) and `v` across it
(from 0 to `style.depth`), side A of the sequence lying towards larger `v`. The canvas maps this frame onto the figure:

* horizontal: x = u, y = v, i.e. the sequence runs from left to right and side A is at the top.
* vertical: x = v, y = length - u, i.e. the sequence runs from top to bottom and side A is on the right.

Text either runs along u or along v and is always anchored at its center, so the space a label takes up in the logical
frame does not depend on the orientation. Shapes and annotations are collected in lists and assigned to the figure in
one go, which is much faster than adding them one by one.
"""

import math
from dataclasses import dataclass
from enum import Enum

import plotly.graph_objects as go

from protein_sequencing.plotting.style import Orientation, PlotStyle
from protein_sequencing.text import measure


class PlotTooSmallError(ValueError):
    """The figure is too small for everything that has to be drawn on it."""


class Direction(Enum):
    """The direction a text runs in, see the module documentation."""

    U = "u"
    V = "v"


@dataclass(frozen=True)
class Box:
    """An axis aligned rectangle in the logical frame."""

    u0: float
    v0: float
    u1: float
    v1: float

    @classmethod
    def around(cls, u: float, v: float, du: float, dv: float) -> "Box":
        return cls(u - du / 2, v - dv / 2, u + du / 2, v + dv / 2)

    def overlaps(self, other: "Box", margin: float = 0) -> bool:
        return (
            self.u0 < other.u1 + margin
            and other.u0 < self.u1 + margin
            and self.v0 < other.v1 + margin
            and other.v0 < self.v1 + margin
        )

    def within(self, other: "Box", tolerance: float = 1e-6) -> bool:
        return (
            self.u0 >= other.u0 - tolerance
            and self.v0 >= other.v0 - tolerance
            and self.u1 <= other.u1 + tolerance
            and self.v1 <= other.v1 + tolerance
        )


@dataclass(frozen=True)
class TextExtent:
    """The space a text takes up in the logical frame."""

    du: float
    dv: float


# Space between text and anything around it
TEXT_PADDING = 3


class Canvas:
    def __init__(self, style: PlotStyle):
        self.style = style
        self.length = style.length
        self.depth = style.depth
        self.bounds = Box(0, 0, self.length, self.depth)
        self._shapes: list[dict] = []
        self._annotations: list[dict] = []

    @property
    def horizontal(self) -> bool:
        return self.style.orientation == Orientation.HORIZONTAL

    @property
    def screen_horizontal(self) -> Direction:
        """The direction in which text reads normally, i.e. is not rotated."""
        return Direction.U if self.horizontal else Direction.V

    def to_xy(self, u: float, v: float) -> tuple[float, float]:
        if self.horizontal:
            return u, v
        return v, self.length - u

    # Text

    def _angle(self, direction: Direction, rotation: float) -> float:
        """Plotly text angle (degrees, clockwise) of a text running in `direction`, turned by `rotation` degrees
        counterclockwise."""
        if direction == Direction.U:
            base = 0 if self.horizontal else 90
        else:
            base = -90 if self.horizontal else 0
        return base - rotation

    def text_extent(
        self,
        text: str,
        direction: Direction,
        size: float | None = None,
        bold: bool = False,
        rotation: float = 0,
    ) -> TextExtent:
        """The space a text takes up, with its bounding box if it is turned by `rotation` degrees."""
        text_size = measure(text, size or self.style.font_size, bold)
        along = text_size.width
        across = text_size.height
        if rotation:
            radians = math.radians(rotation)
            along, across = (
                abs(along * math.cos(radians)) + abs(across * math.sin(radians)),
                abs(along * math.sin(radians)) + abs(across * math.cos(radians)),
            )
        if direction == Direction.U:
            return TextExtent(along, across)
        return TextExtent(across, along)

    def text(
        self,
        u: float,
        v: float,
        text: str,
        direction: Direction,
        color: str = "black",
        size: float | None = None,
        bold: bool = False,
        background: str | None = None,
        rotation: float = 0,
        align: str = "center",
        name: str = "",
    ) -> Box:
        """Draw a text centered at (u, v) and return the box it occupies."""
        x, y = self.to_xy(u, v)
        if bold:
            text = f"<b>{text}</b>"
        annotation = dict(
            x=x,
            y=y,
            xref="x",
            yref="y",
            text=text,
            showarrow=False,
            xanchor="center",
            yanchor="middle",
            textangle=self._angle(direction, rotation),
            align=align,
            borderpad=0,
            font=dict(
                family=self.style.font_family,
                size=size or self.style.font_size,
                color=color,
            ),
            name=name,
        )
        if background is not None:
            annotation["bgcolor"] = background
        self._annotations.append(annotation)
        extent = self.text_extent(text, direction, size, rotation=rotation)
        return Box.around(u, v, extent.du, extent.dv)

    # Shapes

    def rect(
        self,
        box: Box,
        fill: str | None = None,
        line_color: str | None = None,
        line_width: float = 1,
        name: str = "",
    ) -> None:
        x0, y0 = self.to_xy(box.u0, box.v0)
        x1, y1 = self.to_xy(box.u1, box.v1)
        self._shapes.append(
            dict(
                type="rect",
                x0=min(x0, x1),
                y0=min(y0, y1),
                x1=max(x0, x1),
                y1=max(y0, y1),
                xref="x",
                yref="y",
                fillcolor=fill or "rgba(0,0,0,0)",
                line=dict(
                    color=line_color or "rgba(0,0,0,0)",
                    width=line_width if line_color else 0,
                ),
                layer="above",
                name=name,
            )
        )

    def polygon(
        self,
        points: list[tuple[float, float]],
        fill: str | None = None,
        line_color: str | None = None,
        line_width: float = 1,
        name: str = "",
    ) -> None:
        self._path(
            points,
            closed=True,
            fill=fill,
            line_color=line_color,
            line_width=line_width,
            name=name,
        )

    def polyline(
        self,
        points: list[tuple[float, float]],
        color: str = "black",
        width: float = 1,
        name: str = "",
    ) -> None:
        self._path(
            points,
            closed=False,
            fill=None,
            line_color=color,
            line_width=width,
            name=name,
        )

    def _path(
        self,
        points: list[tuple[float, float]],
        closed: bool,
        fill: str | None,
        line_color: str | None,
        line_width: float,
        name: str,
    ) -> None:
        coordinates = [self.to_xy(u, v) for u, v in points]
        path = "M " + " L ".join(f"{x:.3f},{y:.3f}" for x, y in coordinates)
        if closed:
            path += " Z"
        self._shapes.append(
            dict(
                type="path",
                path=path,
                xref="x",
                yref="y",
                fillcolor=fill or "rgba(0,0,0,0)",
                line=dict(
                    color=line_color or "rgba(0,0,0,0)",
                    width=line_width if line_color else 0,
                ),
                layer="above",
                name=name,
            )
        )

    def figure(self) -> go.Figure:
        width, height = (
            (self.length, self.depth) if self.horizontal else (self.depth, self.length)
        )
        axis = dict(visible=False, fixedrange=True, showgrid=False, zeroline=False)
        figure = go.Figure()
        figure.update_layout(
            width=width,
            height=height,
            autosize=False,
            margin=dict(l=0, r=0, t=0, b=0, pad=0),
            xaxis=dict(range=[0, width], **axis),
            yaxis=dict(range=[0, height], **axis),
            plot_bgcolor="white",
            paper_bgcolor="white",
            showlegend=False,
            hovermode=False,
            font=dict(family=self.style.font_family, size=self.style.font_size),
            shapes=self._shapes,
            annotations=self._annotations,
        )
        return figure
