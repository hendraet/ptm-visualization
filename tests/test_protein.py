import pytest

from protein_sequencing import alignment
from protein_sequencing.protein import (
    FASTA_PARSE_ERROR,
    Isoform,
    Protein,
    Segment,
    SequencePosition,
    find_alternative_exon,
    read_fasta,
)
from tests.conftest import GFAP_DIR, protein

# Unrelated stretches, so that the aligner has no reason to align them residue by residue
PREFIX = "MSERRVVVTSHHGAPLLDKEQNWFCYPGAMDLRSTQELKAIVHTEW"
SUFFIX = "GSEPLKQRTDAFMNWVCIYHHERKLPTAGDSVNMQELRWAFKTPEDG"
EXON_1 = "DDWWYYCCHHMMFFRRDDWWYY"
EXON_2 = "PPGGAASSTTPPGGNNAA"


def write_fasta(tmp_path, *isoforms: tuple[str, str]):
    path = tmp_path / "protein.fasta"
    path.write_text(
        "".join(
            f">sp|{accession}|TEST_HUMAN Test protein OS=Homo sapiens OX=9606 GN=TEST PE=1 SV=1\n{sequence}\n"
            for accession, sequence in isoforms
        )
    )
    return path


def test_gfap_alternative_exon():
    gfap = protein("gfap")
    exon = gfap.exon
    assert [isoform.accession for isoform in gfap.isoforms] == ["P14136-1", "P14136-3"]
    assert (exon.start, exon.length) == (390, 42)
    assert (exon.exon_1.isoforms, exon.exon_1.length) == (("P14136-1",), 42)
    assert (exon.exon_2.isoforms, exon.exon_2.length) == (("P14136-3",), 41)
    assert gfap.length == 432


def test_gfap_locate():
    gfap = protein("gfap")
    alpha, epsilon = gfap.isoforms
    # Before the exon both isoforms share their numbering
    assert gfap.locate(alpha, 0) == SequencePosition(1)
    assert gfap.locate(epsilon, 389) == SequencePosition(390)
    # R390 is the last residue before the exon (it used to be counted as part of the exon)
    assert alpha.sequence[389] == "R"
    assert gfap.locate(alpha, 389).segment == Segment.GENERAL
    # Within the exon, each variant is numbered in its own isoform
    assert gfap.locate(alpha, 390) == SequencePosition(391, Segment.EXON_1)
    assert gfap.locate(alpha, 431) == SequencePosition(432, Segment.EXON_1)
    assert gfap.locate(epsilon, 430) == SequencePosition(431, Segment.EXON_2)


def test_locate_matches_the_sequence_of_every_isoform():
    for name in ("gfap", "tau_5_8", "tau_7_8", "satb1"):
        aligned_protein = protein(name)
        reference = aligned_protein.isoforms[0]
        for isoform in aligned_protein.isoforms:
            for index, residue in enumerate(isoform.sequence):
                position = aligned_protein.locate(isoform, index)
                if position.segment == Segment.GENERAL:
                    expected = reference.aligned_sequence[
                        _column(aligned_protein, position)
                    ]
                    if expected != "-":
                        assert residue == expected, (name, isoform.accession, index)
                else:
                    variant = aligned_protein.exon.variant(position.segment)
                    assert (
                        variant.sequence[
                            position.position - aligned_protein.exon.start - 1
                        ]
                        == residue
                    )


def _column(aligned_protein: Protein, position: SequencePosition) -> int:
    exon = aligned_protein.exon
    if exon is None or position.position <= exon.start:
        return position.position - 1
    return (
        position.position
        - 1
        - exon.length
        + (exon.alignment_end - exon.alignment_start)
    )


def test_tau_exon_skipping_isoform_keeps_the_junction_residue():
    # Clustal Omega aligns the K274 of the isoform without exon 10 with S305 of the full length isoform
    tau = protein("tau_5_8")
    full_length, skipping = tau.isoforms
    assert skipping.accession == "P10636-5"
    junction = skipping.sequence.find("HQPGGGKVQIVYK") + 6
    assert skipping.sequence[junction] == "K"
    assert tau.locate(skipping, junction) == SequencePosition(274)
    assert full_length.sequence[273] == "K"


def test_cassette_exons_are_not_alternative_exons():
    assert protein("tau_5_8").exon is None
    assert protein("tau_7_8").exon is None
    assert protein("satb1").exon is None
    assert protein("satb1").length == 795


def test_synthetic_alternative_exon_in_the_middle(tmp_path):
    fasta = write_fasta(
        tmp_path,
        ("Q00001", PREFIX + EXON_1 + SUFFIX),
        ("Q00001-2", PREFIX + EXON_2 + SUFFIX),
    )
    synthetic = Protein.from_fasta(fasta)
    exon = synthetic.exon
    assert exon.start == len(PREFIX)
    assert (exon.exon_1.sequence, exon.exon_2.sequence) == (EXON_1, EXON_2)
    assert synthetic.length == len(PREFIX) + len(EXON_1) + len(SUFFIX)
    first, second = synthetic.isoforms
    # After the exon, both isoforms continue with the same numbering
    assert synthetic.locate(first, len(PREFIX) + len(EXON_1)) == SequencePosition(
        exon.end + 1
    )
    assert synthetic.locate(second, len(PREFIX) + len(EXON_2)) == SequencePosition(
        exon.end + 1
    )
    assert synthetic.locate(second, len(PREFIX)) == SequencePosition(
        len(PREFIX) + 1, Segment.EXON_2
    )


def test_synthetic_alternative_exon_at_the_start(tmp_path):
    fasta = write_fasta(
        tmp_path, ("Q00001", EXON_1 + SUFFIX), ("Q00001-2", EXON_2 + SUFFIX)
    )
    synthetic = Protein.from_fasta(fasta)
    assert synthetic.exon.start == 0
    first, second = synthetic.isoforms
    assert synthetic.locate(first, 0) == SequencePosition(1, Segment.EXON_1)
    assert synthetic.locate(second, 0) == SequencePosition(1, Segment.EXON_2)
    assert synthetic.locate(second, len(EXON_2)) == SequencePosition(len(EXON_1) + 1)


def test_order_key_orders_positions_as_drawn():
    gfap = protein("gfap")
    positions = [
        SequencePosition(395, Segment.EXON_2),
        SequencePosition(400, Segment.EXON_1),
        SequencePosition(10),
        SequencePosition(391, Segment.EXON_1),
    ]
    assert sorted(positions, key=gfap.order_key) == [
        positions[2],
        positions[3],
        positions[1],
        positions[0],
    ]


def test_find_peptide_prefers_the_longest_isoform():
    gfap = protein("gfap")
    isoform, index = gfap.find_peptide(gfap.isoforms[0].sequence[10:30])
    assert (isoform.accession, index) == ("P14136-1", 10)
    assert gfap.find_peptide("XXXXXXX") is None


def test_more_than_two_exon_variants_are_rejected():
    isoforms = [
        Isoform(accession, "", aligned)
        for accession, aligned in (
            ("A-1", "MMMMMMAAAAAAAAMMMMMM"),
            ("A-2", "MMMMMMCCCCCCCCMMMMMM"),
            ("A-3", "MMMMMMDDDDDDDDMMMMMM"),
        )
    ]
    with pytest.raises(ValueError, match="more than 2 different exons"):
        find_alternative_exon(isoforms)


def test_variants_of_an_exon_are_grouped():
    # Isoforms 1 and 3 carry the same exon apart from one substitution
    isoforms = [
        Isoform(accession, aligned.replace("-", ""), aligned)
        for accession, aligned in (
            ("A-1", "MMMMMMAAAAAAAAMMMMMM"),
            ("A-2", "MMMMMMCCCCCCCCMMMMMM"),
            ("A-3", "MMMMMMAAAAAAACMMMMMM"),
        )
    ]
    exon = find_alternative_exon(isoforms)
    assert exon.exon_1.isoforms == ("A-1", "A-3")
    assert exon.exon_2.isoforms == ("A-2",)


def test_short_substitutions_are_not_exons():
    isoforms = [
        Isoform("A-1", "", "MMMMMMAAAMMMMMM"),
        Isoform("A-2", "", "MMMMMMCCCMMMMMM"),
    ]
    assert find_alternative_exon(isoforms) is None


def test_shift_gaps_prefers_matching_residues():
    reference = "GGGKVQIINKSVQIVY"
    assert alignment.shift_gaps("GGG-------KVQIVY", reference) == "GGGK-------VQIVY"
    # Nothing to improve
    assert alignment.shift_gaps("GGGK-------VQIVY", reference) == "GGGK-------VQIVY"
    assert alignment.shift_gaps(reference, reference) == reference


def test_read_fasta_adds_the_canonical_isoform_suffix():
    records = read_fasta(GFAP_DIR / "uniprotkb_P14136.fasta")
    assert [record.id for record in records] == ["P14136-1", "P14136-3"]


@pytest.mark.parametrize(
    "file, message",
    [
        ("malformed.fasta", FASTA_PARSE_ERROR),
        (
            "non_matching_isoform_ids.fasta",
            "There seem to be isoforms of different proteins in the fasta file",
        ),
    ],
)
def test_read_fasta_errors(file, message):
    with pytest.raises(ValueError, match=message):
        read_fasta(GFAP_DIR / file)


def test_read_fasta_without_sequences(tmp_path):
    empty = tmp_path / "empty.fasta"
    empty.write_text("")
    with pytest.raises(ValueError, match="Error parsing fasta file"):
        read_fasta(empty)


def test_read_fasta_duplicate_isoforms(tmp_path):
    fasta = write_fasta(tmp_path, ("Q00001", PREFIX), ("Q00001", SUFFIX))
    with pytest.raises(ValueError, match="same isoform more than once"):
        read_fasta(fasta)


def test_single_isoform_needs_no_alignment(tmp_path):
    single = Protein.from_fasta(write_fasta(tmp_path, ("Q00001", PREFIX)))
    assert single.exon is None
    assert single.length == len(PREFIX)
    assert single.locate(single.isoforms[0], 4) == SequencePosition(5)
