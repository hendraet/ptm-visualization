"""Reading the geometry of a finished figure back, to check what a viewer would see."""

import re
from dataclasses import dataclass

import plotly.graph_objects as go

from protein_sequencing.text import measure

# Rounding of the text measurement and of Plotly's text layout
TOLERANCE = 0.5


@dataclass(frozen=True)
class Rect:
    name: str
    x0: float
    y0: float
    x1: float
    y1: float
    text: str = ""

    def overlaps(self, other: "Rect") -> bool:
        return (
            self.x0 < other.x1 - TOLERANCE
            and other.x0 < self.x1 - TOLERANCE
            and self.y0 < other.y1 - TOLERANCE
            and other.y0 < self.y1 - TOLERANCE
        )

    def within(self, other: "Rect") -> bool:
        return (
            self.x0 >= other.x0 - TOLERANCE
            and self.y0 >= other.y0 - TOLERANCE
            and self.x1 <= other.x1 + TOLERANCE
            and self.y1 <= other.y1 + TOLERANCE
        )


def canvas(figure: go.Figure) -> Rect:
    return Rect("canvas", 0, 0, figure.layout.width, figure.layout.height)


def text_rects(figure: go.Figure) -> list[Rect]:
    rects = []
    for annotation in figure.layout.annotations:
        size = measure(annotation.text, annotation.font.size)
        width, height = size.width, size.height
        angle = annotation.textangle or 0
        if abs(angle) == 90:
            width, height = height, width
        elif angle:
            raise AssertionError(f"Unexpected text angle {angle}")
        rects.append(
            Rect(
                annotation.name or "",
                annotation.x - width / 2,
                annotation.y - height / 2,
                annotation.x + width / 2,
                annotation.y + height / 2,
                annotation.text,
            )
        )
    return rects


def _path_points(path: str) -> list[tuple[float, float]]:
    return [(float(x), float(y)) for x, y in re.findall(r"(-?[\d.]+),(-?[\d.]+)", path)]


def shape_rects(figure: go.Figure) -> list[Rect]:
    rects = []
    for shape in figure.layout.shapes:
        if shape.type == "rect":
            rects.append(Rect(shape.name or "", shape.x0, shape.y0, shape.x1, shape.y1))
        else:
            points = _path_points(shape.path)
            xs, ys = [x for x, _ in points], [y for _, y in points]
            rects.append(Rect(shape.name or "", min(xs), min(ys), max(xs), max(ys)))
    return rects


def polylines(figure: go.Figure, name: str) -> list[list[tuple[float, float]]]:
    return [
        _path_points(shape.path) for shape in figure.layout.shapes if shape.name == name
    ]


def _segments_cross(a, b, c, d) -> bool:
    """Whether the segments ab and cd cross in a point that is not an end point of both."""

    def orientation(p, q, r):
        value = (q[1] - p[1]) * (r[0] - q[0]) - (q[0] - p[0]) * (r[1] - q[1])
        return 0 if abs(value) < 1e-6 else (1 if value > 0 else -1)

    o1, o2, o3, o4 = (
        orientation(a, b, c),
        orientation(a, b, d),
        orientation(c, d, a),
        orientation(c, d, b),
    )
    return o1 * o2 < 0 and o3 * o4 < 0


def lines_cross(
    first: list[tuple[float, float]], second: list[tuple[float, float]]
) -> bool:
    return any(
        _segments_cross(a, b, c, d)
        for a, b in zip(first, first[1:])
        for c, d in zip(second, second[1:])
    )


# Texts that are meant to lie on a shape
TEXT_ON_SHAPE = {("region-label", "region"), ("group-label", "group-cell")}


def assert_readable(figure: go.Figure) -> None:
    """Everything lies within the figure, no texts overlap each other or other elements, leader lines do not cross."""
    bounds = canvas(figure)
    texts = text_rects(figure)
    shapes = shape_rects(figure)
    for rect in texts + shapes:
        assert rect.within(bounds), f"{rect} lies outside of the figure {bounds}"
    for i, text in enumerate(texts):
        for other in texts[i + 1 :]:
            assert not text.overlaps(other), f"{text} overlaps {other}"
        for shape in shapes:
            if shape.name in ("leader-line", "grid-line", "cleavage-range"):
                continue
            if (text.name, shape.name) in TEXT_ON_SHAPE:
                continue
            assert not text.overlaps(shape), f"{text} overlaps {shape}"
    lines = polylines(figure, "leader-line")
    for i, line in enumerate(lines):
        for other in lines[i + 1 :]:
            assert not lines_cross(
                line, other
            ), f"Leader lines {line} and {other} cross"
