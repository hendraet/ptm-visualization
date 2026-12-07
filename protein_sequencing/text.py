"""Approximate text measurement, so that layouts can check whether labels fit before they are drawn.

Plotly lays text out in the browser (or in Kaleido for exports), so the exact size of a label is not known while a
figure is built. Instead of guessing from the number of characters, the width is summed from the advance widths of
Helvetica, which Arial shares metric for metric. Other sans-serif fonts are close enough for layout purposes, and all
layouts keep a bit of padding around text anyway.
"""

import re
from dataclasses import dataclass

# Advance widths of Helvetica in 1/1000 em (Adobe Core 14 AFM), for the printable ASCII range.
_HELVETICA_WIDTHS = dict(
    zip(
        " !\"#$%&'()*+,-./0123456789:;<=>?@ABCDEFGHIJKLMNOPQRSTUVWXYZ[\\]^_`abcdefghijklmnopqrstuvwxyz{|}~",
        (
            [
                278,
                278,
                355,
                556,
                556,
                889,
                667,
                191,
                333,
                333,
                389,
                584,
                278,
                333,
                278,
                278,
            ]
            + [556] * 10
            + [278, 278, 584, 584, 584, 556, 1015]
            + [667, 667, 722, 722, 667, 611, 778, 722, 278, 500, 667, 556, 833]
            + [722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611]
            + [278, 278, 278, 469, 556, 333]
            + [556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500, 222, 833]
            + [556, 556, 556, 556, 333, 500, 278, 556, 500, 722, 500, 500, 500]
            + [334, 260, 334, 584]
        ),
    )
)
# Used for characters outside the table, e.g. Greek letters in region names.
_DEFAULT_WIDTH = 600
# Bold glyphs are wider; Helvetica-Bold is about 10% wider on average.
_BOLD_FACTOR = 1.1
# Height of one line of text relative to the font size, including ascenders and descenders.
LINE_HEIGHT = 1.25

LINE_BREAK = "<br>"


@dataclass(frozen=True)
class TextSize:
    """Width and height of a (possibly multi-line) text in pixels, before any rotation."""

    width: float
    height: float


_TAG = re.compile(r"<[^>]*>")


def text_lines(text: str) -> list[str]:
    """Split a text at Plotly's line breaks and strip the HTML tags Plotly understands for styling."""
    return [_TAG.sub("", line) for line in str(text).split(LINE_BREAK)]


def text_width(text: str, font_size: float, bold: bool = False) -> float:
    """Width of the widest line of a text in pixels. Lines wrapped in <b> count as bold."""
    widths = []
    for line in str(text).split(LINE_BREAK):
        factor = font_size / 1000 * (_BOLD_FACTOR if bold or "<b>" in line else 1)
        widths.append(
            sum(
                _HELVETICA_WIDTHS.get(char, _DEFAULT_WIDTH)
                for char in _TAG.sub("", line)
            )
            * factor
        )
    return max(widths)


def line_height(font_size: float) -> float:
    """Height of a single line of text in pixels."""
    return font_size * LINE_HEIGHT


def measure(text: str, font_size: float, bold: bool = False) -> TextSize:
    """Size of a text in pixels, before any rotation."""
    return TextSize(
        width=text_width(text, font_size, bold),
        height=line_height(font_size) * len(text_lines(text)),
    )
