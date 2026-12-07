"""The protein drawn as a bar of regions, and the mapping from sequence positions to the logical frame.

Both variants of an alternative exon are drawn one after the other, separated by a gap and with slanted edges, so
that the bar is `protein.length - exon.length + exon_1.length + exon_2.length` residues long.
"""

from dataclasses import dataclass

from protein_sequencing.plotting.canvas import TEXT_PADDING, Box, Canvas, Direction
from protein_sequencing.plotting.style import PlotStyle
from protein_sequencing.protein import Protein, Segment, SequencePosition
from protein_sequencing.regions import RegionSpan

OUTLINE_COLOR = "#A0A0A0"
OUTLINE_WIDTH = 1.5
TERMINUS_LABEL_COLOR = "#808080"


@dataclass(frozen=True)
class SequenceTrack:
    """The sequence bar between u0 and u1, centered at v and `thickness` thick."""

    protein: Protein
    spans: list[RegionSpan]
    u0: float
    u1: float
    v: float
    thickness: float
    exon_gap: float

    @property
    def v_a(self) -> float:
        """Edge of the bar on side A."""
        return self.v + self.thickness / 2

    @property
    def v_b(self) -> float:
        """Edge of the bar on side B."""
        return self.v - self.thickness / 2

    def edge(self, side_sign: int) -> float:
        return self.v + side_sign * self.thickness / 2

    @property
    def _gap(self) -> float:
        return self.exon_gap if self.protein.exon is not None else 0

    @property
    def drawn_residues(self) -> int:
        exon = self.protein.exon
        if exon is None:
            return self.protein.length
        return (
            self.protein.length - exon.length + exon.exon_1.length + exon.exon_2.length
        )

    @property
    def residue_width(self) -> float:
        return (self.u1 - self.u0 - self._gap) / self.drawn_residues

    def _drawn_index(self, position: SequencePosition) -> tuple[int, float]:
        """Number of drawn residues before `position` and the gap before it."""
        exon = self.protein.exon
        index = position.position - 1
        if exon is None:
            return index, 0
        segment = position.segment
        if segment == Segment.GENERAL and exon.start < position.position <= exon.end:
            # An isoform without own exon variant within the exon is drawn alongside exon 1
            segment = Segment.EXON_1
        if segment == Segment.EXON_1:
            return index, 0
        if segment == Segment.EXON_2:
            return index + exon.exon_1.length, self._gap
        if position.position <= exon.start:
            return index, 0
        # After the exon both variants are drawn
        return (
            index - exon.length + exon.exon_1.length + exon.exon_2.length,
            self._gap,
        )

    def u_before(self, position: SequencePosition) -> float:
        """Boundary of the residue towards the N-terminus."""
        index, gap = self._drawn_index(position)
        return self.u0 + gap + index * self.residue_width

    def u_of(self, position: SequencePosition) -> float:
        """Center of the residue."""
        return self.u_before(position) + self.residue_width / 2

    def u_after(self, position: SequencePosition) -> float:
        """Boundary of the residue towards the C-terminus, where a cleavage after it (P1) is drawn."""
        return self.u_before(position) + self.residue_width

    def span_u(self, span: RegionSpan) -> tuple[float, float]:
        return (
            self.u_before(SequencePosition(span.start, span.segment)),
            self.u_after(SequencePosition(span.end, span.segment)),
        )

    @property
    def box(self) -> Box:
        return Box(self.u0, self.v_b, self.u1, self.v_a)

    def draw(self, canvas: Canvas, style: PlotStyle) -> None:
        slant = self.thickness / 4
        exon_edges = [
            u
            for span in self.spans
            if span.segment != Segment.GENERAL
            for u in self.span_u(span)
        ]

        def slanted(u: float) -> bool:
            # The ends of the bar stay straight, so that nothing sticks out of it
            return all(abs(u - end) > 1e-6 for end in (self.u0, self.u1)) and any(
                abs(u - edge) < 1e-6 for edge in exon_edges
            )

        for span in self.spans:
            u0, u1 = self.span_u(span)
            slant_0 = slant if slanted(u0) else 0
            slant_1 = slant if slanted(u1) else 0
            points = [
                (u0 - slant_0 / 2, self.v_b),
                (u1 - slant_1 / 2, self.v_b),
                (u1 + slant_1 / 2, self.v_a),
                (u0 + slant_0 / 2, self.v_a),
            ]
            canvas.polygon(
                points,
                fill=style.region_colors.get(span.region.group, "white"),
                line_color=OUTLINE_COLOR,
                line_width=OUTLINE_WIDTH,
                name="region",
            )
            self._draw_region_label(canvas, span, u1 - u0 - (slant_0 + slant_1) / 2)

        terminus_size = style.font_size
        for u, label in (
            (self.u0, "1"),
            (self.u1, str(self.protein.length)),
        ):
            extent = canvas.text_extent(label, canvas.screen_horizontal, terminus_size)
            direction = -1 if label == "1" else 1
            canvas.text(
                u + direction * (TEXT_PADDING + extent.du / 2 + OUTLINE_WIDTH),
                self.v,
                label,
                canvas.screen_horizontal,
                color=TERMINUS_LABEL_COLOR,
                size=terminus_size,
                name="terminus-label",
            )

    def _draw_region_label(
        self, canvas: Canvas, span: RegionSpan, width: float
    ) -> None:
        for label in (span.region.name, span.region.short_name):
            if not label:
                continue
            extent = canvas.text_extent(label, Direction.U)
            if (
                extent.du + 2 * TEXT_PADDING <= width
                and extent.dv <= self.thickness - OUTLINE_WIDTH
            ):
                u0, u1 = self.span_u(span)
                canvas.text(
                    (u0 + u1) / 2, self.v, label, Direction.U, name="region-label"
                )
                return


def terminus_extent(protein: Protein, canvas: Canvas) -> float:
    """Space needed along the sequence on each side for the labels of the termini."""
    return (
        max(
            canvas.text_extent(label, canvas.screen_horizontal).du
            for label in ("1", str(protein.length))
        )
        + 2 * TEXT_PADDING
    )
