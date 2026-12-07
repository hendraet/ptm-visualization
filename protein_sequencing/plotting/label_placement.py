"""Placement of labels along the sequence and of the leader lines connecting them to their sites."""

from collections.abc import Hashable, Sequence


def spread(
    anchors: Sequence[float],
    sizes: Sequence[float],
    lower: float,
    upper: float,
    spacing: float = 0,
) -> list[float] | None:
    """Centers for labels of the given sizes, in the order of `anchors`, that do not overlap, keep `spacing` between
    each other and stay within [lower, upper]. Among all such placements, the one moving the labels the least (in the
    least squares sense) from their anchors is returned, or None if the labels do not fit.

    With offsets o_i = sum of the minimum distances between the centers of the labels before i, the placement is
    c_i = x_i + o_i with non-decreasing x_i. Fitting x_i to a_i - o_i is an isotonic regression, which the pool
    adjacent violators algorithm solves exactly; clipping the result to the bounds keeps it optimal.
    """
    if not anchors:
        return []
    offsets = [0.0]
    for previous, size in zip(sizes, sizes[1:]):
        offsets.append(offsets[-1] + (previous + size) / 2 + spacing)

    lowest = lower + sizes[0] / 2
    highest = upper - sizes[-1] / 2 - offsets[-1]
    if lowest > highest + 1e-9:
        return None

    # Blocks of pooled values as [mean, weight]
    blocks: list[list[float]] = []
    for anchor, offset in zip(anchors, offsets):
        blocks.append([anchor - offset, 1])
        while len(blocks) > 1 and blocks[-2][0] > blocks[-1][0]:
            mean, weight = blocks.pop()
            blocks[-1][0] = (blocks[-1][0] * blocks[-1][1] + mean * weight) / (
                blocks[-1][1] + weight
            )
            blocks[-1][1] += weight

    values = [
        min(max(mean, lowest), highest)
        for mean, weight in blocks
        for _ in range(int(weight))
    ]
    return [value + offset for value, offset in zip(values, offsets)]


def assign_line_levels(
    lines: Sequence[tuple[Hashable, float, float]],
) -> dict[Hashable, int]:
    """Assign each leader line a level, i.e. the distance from the sequence at which it runs parallel to it.

    `lines` holds (key, source, target) tuples, source and target being coordinates along the sequence. Since sources
    and targets are ordered the same way, two lines can only cross if they run in the same direction and their spans
    overlap. For lines running towards smaller coordinates, the one starting further out has to run further away from
    the sequence (otherwise its parallel segment crosses the other one's stem), and vice versa for lines running
    towards larger coordinates. Levels are assigned as longest chains of such overlaps, so that as few levels as
    possible are used. Lines that go straight up get level 0.
    """
    levels: dict[Hashable, int] = {}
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

    for key, _, _ in ordered:
        levels.setdefault(key, 0)
    return levels


def stagger(
    centers: Sequence[float], sizes: Sequence[float], spacing: float = 0
) -> list[int]:
    """Distribute labels with fixed centers over levels so that labels on the same level do not overlap.

    Every label goes to the lowest level whose last label it does not overlap; returns the level of every label.
    """
    order = sorted(range(len(centers)), key=lambda i: centers[i])
    level_ends: list[float] = []
    levels = [0] * len(centers)
    for i in order:
        start = centers[i] - sizes[i] / 2
        for level, end in enumerate(level_ends):
            if start >= end + spacing:
                break
        else:
            level = len(level_ends)
            level_ends.append(float("-inf"))
        level_ends[level] = centers[i] + sizes[i] / 2
        levels[i] = level
    return levels
