"""The checks of tests/geometry.py have to catch broken figures, otherwise the plot tests prove nothing."""

import pytest

from protein_sequencing.plotting.canvas import Box, Canvas, Direction
from protein_sequencing.plotting.style import Orientation, PlotStyle
from tests.geometry import assert_readable, text_rects


def canvas(orientation=Orientation.HORIZONTAL) -> Canvas:
    return Canvas(PlotStyle({}, length=400, depth=200, orientation=orientation))


def test_accepts_a_tidy_figure():
    tidy = canvas()
    tidy.text(50, 100, "S8", Direction.U)
    tidy.text(100, 100, "T35", Direction.V)
    tidy.rect(Box(200, 50, 300, 150), fill="black", name="cell")
    tidy.polyline([(10, 10), (20, 20)], name="leader-line")
    tidy.polyline([(30, 10), (40, 20)], name="leader-line")
    assert_readable(tidy.figure())


def test_detects_overlapping_texts():
    broken = canvas()
    broken.text(50, 100, "Phosphorylation", Direction.U)
    broken.text(60, 100, "S8", Direction.U)
    with pytest.raises(AssertionError, match="overlaps"):
        assert_readable(broken.figure())


def test_detects_rotated_texts_overlapping():
    broken = canvas()
    broken.text(50, 100, "Phosphorylation", Direction.V)
    broken.text(50, 140, "S8", Direction.U)
    with pytest.raises(AssertionError, match="overlaps"):
        assert_readable(broken.figure())


def test_detects_text_on_shapes():
    broken = canvas()
    broken.rect(Box(40, 90, 60, 110), fill="black", name="cell")
    broken.text(50, 100, "S8", Direction.U)
    with pytest.raises(AssertionError, match="overlaps"):
        assert_readable(broken.figure())


@pytest.mark.parametrize("orientation", list(Orientation))
def test_detects_text_outside_of_the_figure(orientation):
    broken = canvas(orientation)
    broken.text(395, 100, "Phosphorylation", Direction.U)
    with pytest.raises(AssertionError, match="outside"):
        assert_readable(broken.figure())


def test_detects_crossing_leader_lines():
    broken = canvas()
    broken.polyline([(10, 10), (50, 50)], name="leader-line")
    broken.polyline([(10, 50), (50, 10)], name="leader-line")
    with pytest.raises(AssertionError, match="cross"):
        assert_readable(broken.figure())


def test_leader_lines_may_share_their_start():
    shared = canvas()
    shared.polyline([(10, 10), (50, 50)], name="leader-line")
    shared.polyline([(10, 10), (20, 50)], name="leader-line")
    assert_readable(shared.figure())


def test_vertical_orientation_maps_the_frame():
    vertical = canvas(Orientation.VERTICAL)
    box = vertical.text(100, 150, "S8", Direction.V)
    figure = vertical.figure()
    assert (figure.layout.width, figure.layout.height) == (200, 400)
    (rect,) = text_rects(figure)
    # u runs downwards, v to the right, and text along v reads normally
    assert figure.layout.annotations[0].textangle == 0
    assert (rect.x0, rect.y0) == pytest.approx((box.v0, 400 - box.u1))
    assert (rect.x1, rect.y1) == pytest.approx((box.v1, 400 - box.u0))
