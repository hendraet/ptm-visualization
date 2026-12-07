"""A protein and its isoforms: reading, alignment, alternative exon detection and the shared coordinate system.

All isoforms of a protein are aligned, and every residue is described by a `SequencePosition` in a single reference
coordinate system, which is also the coordinate system of the regions file:

* Outside of an alternative exon, the reference position is the column of the alignment, i.e. residues that are
  aligned to each other share a position. For proteins with a cassette exon, this is the numbering of the isoform
  that contains the exon.
* An alternative exon is a stretch where two isoforms carry different sequences (e.g. the alternative C-termini of
  GFAP-alpha and GFAP-epsilon). Both variants start right after the residues before the exon, so their residues are
  numbered from there, each in its own isoform. They are told apart by the `Segment` of the position, and the plots
  draw them next to each other. After the exon, the numbering continues after the longer variant.
"""

from bisect import bisect_left
from dataclasses import dataclass
from enum import Enum
from functools import cached_property
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from pyteomics import fasta
from pyteomics.auxiliary import PyteomicsError

from protein_sequencing import alignment

DEFAULT_MIN_EXON_LENGTH = 5


class Segment(str, Enum):
    """The part of the protein a residue belongs to. The values are the ones used in the result files."""

    GENERAL = "general"
    EXON_1 = "exon1"
    EXON_2 = "exon2"


@dataclass(frozen=True, order=True)
class SequencePosition:
    """A residue in the reference coordinate system of a protein, see the module documentation."""

    position: int
    segment: Segment = Segment.GENERAL


@dataclass(frozen=True)
class Isoform:
    accession: str
    sequence: str
    aligned_sequence: str

    def __len__(self) -> int:
        return len(self.sequence)

    @cached_property
    def alignment_columns(self) -> list[int]:
        """Alignment column of every residue of the isoform."""
        return [
            column
            for column, residue in enumerate(self.aligned_sequence)
            if residue != "-"
        ]


@dataclass(frozen=True)
class ExonVariant:
    sequence: str
    isoforms: tuple[str, ...]

    @property
    def length(self) -> int:
        return len(self.sequence)


@dataclass(frozen=True)
class AlternativeExon:
    """Two isoforms carrying different sequences at the same place of the alignment.

    `start` is the number of reference positions before the exon, so the residues of both variants are numbered
    from `start + 1` on.
    """

    alignment_start: int
    alignment_end: int
    exon_1: ExonVariant
    exon_2: ExonVariant
    # Number of residues the longest isoform has within the exon, which is how much room the exon takes in the
    # reference coordinate system
    length: int

    @property
    def start(self) -> int:
        return self.alignment_start

    @property
    def end(self) -> int:
        """Last reference position within the exon."""
        return self.start + self.length

    def variant(self, segment: Segment) -> ExonVariant:
        if segment == Segment.EXON_1:
            return self.exon_1
        if segment == Segment.EXON_2:
            return self.exon_2
        raise ValueError(f"{segment} is not an exon segment")


@dataclass(frozen=True)
class Protein:
    """All isoforms of a protein, aligned, with the alternative exon between them (if there is one)."""

    isoforms: tuple[Isoform, ...]
    exon: AlternativeExon | None

    @classmethod
    def from_fasta(
        cls, fasta_file: str | Path, min_exon_length: int = DEFAULT_MIN_EXON_LENGTH
    ) -> "Protein":
        """Read all isoforms of a protein from a (UniProt style) FASTA file and align them."""
        records = read_fasta(fasta_file)
        aligned = alignment.align(records)
        reference = aligned[max(records, key=len).id]
        aligned = {
            accession: alignment.shift_gaps(sequence, reference)
            for accession, sequence in aligned.items()
        }
        isoforms = tuple(
            sorted(
                (
                    Isoform(record.id, str(record.seq), aligned[record.id])
                    for record in records
                ),
                key=lambda isoform: -len(isoform),
            )
        )
        # The isoform that comes first in the alignment decides which variant is exon 1
        exon = find_alternative_exon(_in_order(isoforms, aligned), min_exon_length)
        return cls(isoforms, exon)

    @property
    def accession(self) -> str:
        """Accession of the protein without isoform suffix, e.g. P14136."""
        return canonical_accession(self.isoforms[0].accession)

    @cached_property
    def length(self) -> int:
        """Length of the protein in reference positions."""
        alignment_length = len(self.isoforms[0].aligned_sequence)
        if self.exon is None:
            return alignment_length
        exon_width = self.exon.alignment_end - self.exon.alignment_start
        return alignment_length - exon_width + self.exon.length

    def isoform(self, accession: str) -> Isoform:
        for isoform in self.isoforms:
            if isoform.accession == accession:
                return isoform
        raise KeyError(f"Unknown isoform {accession}")

    def segment_of(self, isoform: Isoform) -> Segment:
        """The exon segment an isoform's own exon belongs to (GENERAL if it has none)."""
        if self.exon is not None:
            if isoform.accession in self.exon.exon_1.isoforms:
                return Segment.EXON_1
            if isoform.accession in self.exon.exon_2.isoforms:
                return Segment.EXON_2
        return Segment.GENERAL

    def locate(self, isoform: Isoform, index: int) -> SequencePosition:
        """Position of the residue at the 0-based `index` of `isoform` in the reference coordinate system."""
        column = isoform.alignment_columns[index]
        exon = self.exon
        if exon is None or column < exon.alignment_start:
            return SequencePosition(column + 1)
        if column >= exon.alignment_end:
            exon_width = exon.alignment_end - exon.alignment_start
            return SequencePosition(column - exon_width + exon.length + 1)
        residues_before_exon = bisect_left(
            isoform.alignment_columns, exon.alignment_start
        )
        return SequencePosition(
            exon.start + index - residues_before_exon + 1, self.segment_of(isoform)
        )

    def find_peptide(self, peptide: str) -> tuple[Isoform, int] | None:
        """The longest isoform containing the peptide and the 0-based index the peptide starts at."""
        for isoform in self.isoforms:
            index = isoform.sequence.find(peptide)
            if index != -1:
                return isoform, index
        return None

    def order_key(self, position: SequencePosition) -> tuple[int, int]:
        """Sort key that orders positions as they are drawn: before the exon, exon 1, exon 2, after the exon."""
        if position.segment == Segment.EXON_1:
            return 1, position.position
        if position.segment == Segment.EXON_2:
            return 2, position.position
        if self.exon is not None and position.position > self.exon.start:
            return 3, position.position
        return 0, position.position


def _in_order(isoforms: tuple[Isoform, ...], aligned: dict[str, str]) -> list[Isoform]:
    by_accession = {isoform.accession: isoform for isoform in isoforms}
    return [by_accession[accession] for accession in aligned]


def canonical_accession(accession: str) -> str:
    """The accession without isoform suffix, e.g. P14136 for P14136-3."""
    return accession.split("-")[0]


def protein_accession(identifier: str) -> str:
    """The canonical accession of a protein identifier as search engines report it, either a plain accession
    (P14136-3) or a UniProt FASTA identifier (sp|P14136-3|GFAP_HUMAN)."""
    parts = identifier.strip().strip("\"'").split("|")
    return canonical_accession(parts[1] if len(parts) > 1 else parts[0]).strip()


def isoform_accession(accession: str) -> str:
    """The accession with isoform suffix; UniProt leaves it out for the canonical isoform, which is isoform 1."""
    return accession if "-" in accession else f"{accession}-1"


FASTA_PARSE_ERROR = "Error parsing fasta file. Please check the format of the fasta file. Uniprot style is recommended."


def read_fasta(fasta_file: str | Path) -> list[SeqRecord]:
    """Read the isoforms of a single protein from a FASTA file, using the isoform accession as record id."""
    try:
        with fasta.read(str(fasta_file), parser=fasta.parse) as reader:
            entries = [
                (isoform_accession(description["id"]), sequence)
                for description, sequence in reader
            ]
    except PyteomicsError as e:
        raise ValueError(FASTA_PARSE_ERROR) from e

    if not entries or any(not sequence for _, sequence in entries):
        raise ValueError(FASTA_PARSE_ERROR)
    accessions = [accession for accession, _ in entries]
    if len(set(accessions)) != len(accessions):
        raise ValueError(
            f"The fasta file contains the same isoform more than once: {', '.join(accessions)}."
        )
    canonical_forms = sorted(
        {canonical_accession(accession) for accession in accessions}
    )
    if len(canonical_forms) > 1:
        raise ValueError(
            "There seem to be isoforms of different proteins in the fasta file. Found canonical forms: "
            f"{', '.join(canonical_forms)}. Please check the fasta file."
        )
    return [
        SeqRecord(Seq(sequence), id=accession, description="")
        for accession, sequence in entries
    ]


def find_alternative_exon(
    isoforms: list[Isoform], min_exon_length: int = DEFAULT_MIN_EXON_LENGTH
) -> AlternativeExon | None:
    """Find the stretch of the alignment where two isoforms carry different sequences.

    The search starts at columns holding different amino acids. From there, the stretch is extended over
    neighbouring columns that differ as well, either by a gap or by a second amino acid. Stretches in which the
    longest isoform has fewer than `min_exon_length` residues are single substitutions or short indels, not exons,
    and are ignored, as are pure insertions (cassette exons), which do not need special drawing.
    Raises a ValueError if there is more than one alternative exon, which is not supported.
    """
    if len(isoforms) < 2:
        return None

    columns = list(zip(*(isoform.aligned_sequence for isoform in isoforms)))
    kinds = [_column_kind(column) for column in columns]

    exon = None
    column = 0
    while column < len(columns):
        if kinds[column] != _ColumnKind.SUBSTITUTION:
            column += 1
            continue
        start = column
        while start > 0 and kinds[start - 1] == _ColumnKind.INDEL:
            start -= 1
        end = column
        while end < len(columns) and kinds[end] in (
            _ColumnKind.INDEL,
            _ColumnKind.SUBSTITUTION,
        ):
            end += 1
        column = end

        candidate = _exon_from_stretch(isoforms, start, end, min_exon_length)
        if candidate is None:
            continue
        if exon is not None:
            raise ValueError(
                "There are multiple exons in the sequence, currently the tool just supports 1 different exon."
            )
        exon = candidate
    return exon


class _ColumnKind(Enum):
    CONSERVED = 0  # all isoforms carry the same amino acid
    INDEL = 1  # one amino acid, but some isoforms have a gap
    SUBSTITUTION = 2  # different amino acids (with or without gaps)


def _column_kind(column: tuple[str, ...]) -> _ColumnKind:
    amino_acids = set(column) - {"-"}
    if len(amino_acids) > 1:
        return _ColumnKind.SUBSTITUTION
    if "-" in column:
        return _ColumnKind.INDEL
    return _ColumnKind.CONSERVED


def _exon_from_stretch(
    isoforms: list[Isoform], start: int, end: int, min_exon_length: int
) -> AlternativeExon | None:
    residues = {
        isoform.accession: isoform.aligned_sequence[start:end].replace("-", "")
        for isoform in isoforms
    }
    length = max(len(sequence) for sequence in residues.values())
    if length < min_exon_length:
        return None

    variants: list[tuple[str, list[str]]] = []
    for accession, sequence in residues.items():
        if len(sequence) <= min_exon_length:
            continue
        for representative, members in variants:
            if _similar(representative, sequence, min_exon_length):
                members.append(accession)
                break
        else:
            if len(variants) == 2:
                raise ValueError(
                    "There are more than 2 different exons in the sequence."
                )
            variants.append((sequence, [accession]))

    if len(variants) < 2:
        return None
    (exon_1_sequence, exon_1_isoforms), (exon_2_sequence, exon_2_isoforms) = variants
    return AlternativeExon(
        alignment_start=start,
        alignment_end=end,
        exon_1=ExonVariant(
            _longest(residues, exon_1_isoforms, exon_1_sequence),
            tuple(exon_1_isoforms),
        ),
        exon_2=ExonVariant(
            _longest(residues, exon_2_isoforms, exon_2_sequence),
            tuple(exon_2_isoforms),
        ),
        length=length,
    )


def _longest(residues: dict[str, str], accessions: list[str], default: str) -> str:
    return max(
        (residues[accession] for accession in accessions), key=len, default=default
    )


def _similar(exon_1: str, exon_2: str, max_distance: int) -> bool:
    """Whether two exon sequences only differ by a few edits, i.e. are variants of the same exon."""
    if abs(len(exon_1) - len(exon_2)) > 1:
        return False
    return _levenshtein_distance(exon_1, exon_2) <= max_distance


def _levenshtein_distance(a: str, b: str) -> int:
    previous_row = list(range(len(b) + 1))
    for i, char_a in enumerate(a, start=1):
        row = [i]
        for j, char_b in enumerate(b, start=1):
            row.append(
                min(
                    previous_row[j] + 1,
                    row[j - 1] + 1,
                    previous_row[j - 1] + (char_a != char_b),
                )
            )
        previous_row = row
    return previous_row[-1]
