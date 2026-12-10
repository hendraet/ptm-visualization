import pandas as pd
import pytest

from protein_sequencing.preprocessing import (
    CleavageSite,
    ModificationSite,
    PeptideObservation,
    PreprocessingResult,
    build_result,
    preprocess_max_quant,
)
from protein_sequencing.preprocessing.core import merge_cleavage_positions
from protein_sequencing.preprocessing.max_quant import parse_modified_sequence
from protein_sequencing.protein import Protein, Segment, SequencePosition
from tests.conftest import DATASETS, GFAP_DIR, TAU_DIR, protein, result
from tests.test_protein import write_fasta

SEQUENCE = "MAGSKLPTREDWAQSVNKTRPLE"


@pytest.fixture(scope="module")
def simple(tmp_path_factory) -> Protein:
    return Protein.from_fasta(
        write_fasta(tmp_path_factory.mktemp("fasta"), ("Q00001", SEQUENCE))
    )


def peptide(start: int, end: int) -> str:
    """Residues start to end (1-based, inclusive) of SEQUENCE."""
    return SEQUENCE[start - 1 : end]


# Cleavages


def cleavages(protein: Protein, *peptides: str) -> list[CleavageSite]:
    observations = [PeptideObservation("s1", p) for p in peptides]
    return build_result(protein, observations, ["s1"]).cleavage_sites


def test_tryptic_peptides_have_no_cleavages(simple):
    # GSK | LPTR | EDWAQSVNK
    assert cleavages(simple, peptide(6, 9), peptide(10, 18)) == []


def test_cleavages_are_numbered_by_the_residue_before_the_cut(simple):
    # N-terminal cut after G3 (non-tryptic), C-terminal cut after T8 (non-tryptic)
    assert cleavages(simple, peptide(4, 8)) == [CleavageSite(3, 3), CleavageSite(8, 8)]


def test_protein_termini_are_not_cleavages(simple):
    assert cleavages(simple, peptide(1, 3)) == [CleavageSite(3, 3)]
    # P21 | LE: the peptide ends at the C-terminus
    assert cleavages(simple, peptide(22, 23)) == [CleavageSite(21, 21)]


def test_removal_of_the_initiator_methionine_is_a_cut_after_residue_1(simple):
    assert cleavages(simple, peptide(2, 5)) == [CleavageSite(1, 1)]


def test_gfap_cut_after_the_initiator_methionine_is_reported_as_1():
    gfap = protein("gfap")
    # E2..R12 starts right after M1, so the protein was cut between M1 and E2 (the C-terminus is tryptic)
    assert cleavages(gfap, "ERRRITSAARR") == [CleavageSite(1, 1)]
    # M1..T7 still contains M1: only the cut after T7 is a cleavage, the protein's own start is not
    assert cleavages(gfap, "MERRRIT") == [CleavageSite(7, 7)]


def test_neighbouring_cleavages_are_merged(simple):
    # Cuts after A2, G3 and S4
    assert cleavages(simple, peptide(3, 9), peptide(4, 9), peptide(5, 9)) == [
        CleavageSite(2, 4)
    ]


def test_cleavage_frequency_is_the_fraction_of_positions_detected(simple):
    observations = [
        PeptideObservation("s1", peptide(3, 9)),
        PeptideObservation("s2", peptide(4, 9)),
        PeptideObservation("s2", peptide(5, 9)),
    ]
    built = build_result(simple, observations, ["s1", "s2", "s3"])
    (site,) = built.cleavage_sites
    assert built.cleavages[site].tolist() == pytest.approx([1 / 3, 2 / 3, 0])


def test_merging_respects_segments():
    gfap = protein("gfap")
    positions = [
        SequencePosition(395, Segment.EXON_1),
        SequencePosition(396, Segment.EXON_2),
        SequencePosition(396, Segment.EXON_1),
    ]
    assert merge_cleavage_positions(positions, gfap) == [
        CleavageSite(395, 396, Segment.EXON_1),
        CleavageSite(396, 396, Segment.EXON_2),
    ]


def test_cleavages_can_be_disabled_per_observation(simple):
    observations = [PeptideObservation("s1", peptide(4, 8), use_for_cleavages=False)]
    assert build_result(simple, observations, ["s1"]).cleavage_sites == []


# Modifications


def test_modifications_are_located_on_the_protein(simple):
    observations = [
        PeptideObservation("s1", peptide(4, 9), (("Phospho", 1), ("Acetyl", 2)))
    ]
    built = build_result(simple, observations, ["s1"])
    assert built.modification_sites == [
        ModificationSite("Phospho", "S", SequencePosition(4)),
        ModificationSite("Acetyl", "K", SequencePosition(5)),
    ]


def test_n_terminal_modifications_are_ignored(simple):
    observations = [PeptideObservation("s1", peptide(4, 9), (("Acetyl", 0),))]
    assert build_result(simple, observations, ["s1"]).modification_sites == []


def test_deamidated_arginine_is_citrullination(simple):
    observations = [PeptideObservation("s1", peptide(6, 9), (("Deamidated", 4),))]
    (site,) = build_result(simple, observations, ["s1"]).modification_sites
    assert (site.modification, site.label) == ("Citrullination", "R9")


def test_samples_without_sites_are_kept(simple):
    observations = [PeptideObservation("s1", peptide(6, 9), (("Phospho", 3),))]
    built = build_result(simple, observations, ["s1", "s2"], {"s1": "A", "s2": "A"})
    assert built.modifications.iloc[:, 0].tolist() == [True, False]
    assert built.sample_groups.tolist() == ["A", "A"]


def test_unknown_peptides_are_skipped(simple):
    built = build_result(
        simple, [PeptideObservation("s1", "WWWWWW", (("Phospho", 1),))], ["s1"]
    )
    assert built.modification_sites == [] and built.cleavage_sites == []


def test_observations_from_unlisted_samples_are_rejected(simple):
    with pytest.raises(ValueError, match="not listed as measured"):
        build_result(simple, [PeptideObservation("s9", peptide(6, 9))], ["s1"])


# MaxQuant


@pytest.mark.parametrize(
    "modified, expected",
    [
        ("_AS(Phospho (STY))M(Oxidation (M))K_", [("Phospho", 2), ("Oxidation", 3)]),
        ("_(Acetyl (Protein N-term))AS(ph)K_", [("Phospho", 2)]),
        ("_(Acetyl (N-term))ASK_", [("Acetyl", 0)]),
        ("_AS(ox)K(gg)_", [("Oxidation", 2), ("GG", 3)]),
        ("_R(Deamidation (NQ))K_", [("Deamidation", 1)]),
        ("_PEPTIDEK_", []),
    ],
)
def test_parse_modified_sequence(modified, expected):
    assert parse_modified_sequence(modified) == expected


def test_parse_modified_sequence_unbalanced():
    with pytest.raises(ValueError, match="Unbalanced"):
        parse_modified_sequence("_AS(Phospho (STY)K_")


def evidence(**columns) -> pd.DataFrame:
    rows = {
        "Sequence": [peptide(4, 9)],
        "Modified sequence": [f"_S(Phospho (STY)){peptide(5, 9)}_"],
        "Protein ID": ["Q00001"],
        "Sample": ["s1"],
        "PEP": [0.001],
    }
    rows.update(columns)
    return pd.DataFrame(rows)


def test_max_quant_uses_only_confident_modifications(simple):
    assert len(preprocess_max_quant(evidence(), simple).modification_sites) == 1
    unconfident = preprocess_max_quant(evidence(PEP=[0.5]), simple)
    assert unconfident.modification_sites == []
    # Cleavages are taken from all identifications
    assert unconfident.cleavage_sites == [CleavageSite(3, 3)]


def test_max_quant_matches_protein_ids_exactly(simple):
    # Q000011 merely starts with the accession, regular expression characters must not cause trouble either
    for protein_id in ["Q000011", "Q0000.", "XQ00001"]:
        with pytest.raises(ValueError, match="No matching isoform IDs"):
            preprocess_max_quant(evidence(**{"Protein ID": [protein_id]}), simple)
    for protein_id in ["Q00001-2", "P12345;Q00001", "Q00001;P12345"]:
        assert preprocess_max_quant(
            evidence(**{"Protein ID": [protein_id]}), simple
        ).modification_sites


def test_max_quant_handles_missing_protein_ids(simple):
    df = pd.concat([evidence(), evidence(**{"Protein ID": [None]})])
    assert len(preprocess_max_quant(df, simple).sample_groups) == 1


def test_max_quant_does_not_change_its_input():
    df = DATASETS["gfap"].evidence_df()
    original = df.copy()
    preprocess_max_quant(
        df,
        protein("gfap"),
        metadata_df=DATASETS["gfap"].metadata_df(),
        metadata_column="Group",
    )
    pd.testing.assert_frame_equal(df, original)


@pytest.mark.parametrize(
    "name", [name for name, dataset in DATASETS.items() if dataset.expected]
)
@pytest.mark.parametrize("with_groups", [True, False])
def test_max_quant_expected_results(name, with_groups, tmp_path):
    if name == "gfap_extended" and not with_groups:
        pytest.skip("No expected results without groups")
    mods, cleavages = result(name, with_groups).write_csv(tmp_path / "result")
    suffix = "_with_groups" if with_groups else ""
    expected = DATASETS[name].expected
    assert (
        mods.read_text()
        == (expected / f"expected_modifications{suffix}.csv").read_text()
    )
    assert (
        cleavages.read_text()
        == (expected / f"expected_cleavages{suffix}.csv").read_text()
    )


@pytest.mark.parametrize("name", DATASETS)
def test_sites_match_the_fasta(name):
    """Every site, checked against the isoform it is numbered in, independently of the coordinate mapping."""
    aligned = protein(name)

    def residue(position: SequencePosition) -> str:
        if position.segment == Segment.GENERAL:
            isoform = aligned.isoforms[0]
        else:
            isoform = aligned.isoform(
                aligned.exon.variant(position.segment).isoforms[0]
            )
        return isoform.sequence[position.position - 1]

    preprocessed = result(name)
    assert preprocessed.modification_sites
    for site in preprocessed.modification_sites:
        assert residue(site.position) == site.amino_acid, site
    for site in preprocessed.cleavage_sites:
        for position in site.positions:
            # Cuts after K and R are tryptic and not reported
            assert residue(position) not in "KR" or position.position == 1, site


def test_group_denominator_counts_all_measured_samples():
    tau = result("tau_5_8")
    tau_evidence = DATASETS["tau_5_8"].evidence_df()
    metadata = DATASETS["tau_5_8"].metadata_df().set_index("Sample")["Group"]
    measured = tau_evidence.loc[
        tau_evidence["Protein ID"].str.contains("P10636", na=False), "Sample"
    ].unique()
    expected_sizes = metadata.loc[measured].value_counts().to_dict()
    assert tau.sample_groups.value_counts().to_dict() == expected_sizes
    # Including the samples in which no modification was found at all
    assert (~tau.modifications.any(axis=1)).sum() > 0


def test_gfap_key_locations():
    # The extended GFAP evidence has mocked modifications at the sequence start, before the exon and at both ends of
    # both exon variants
    sites = {site.id for site in result("gfap_extended").modification_sites}
    assert {"GG(R)@390_general", "Phospho(S)@409_exon2"} <= sites
    exon_sites = {
        site.position
        for site in result("gfap_extended").modification_sites
        if site.position.segment != Segment.GENERAL
    }
    assert (
        SequencePosition(391, Segment.EXON_1) in exon_sites
        or SequencePosition(432, Segment.EXON_1) in exon_sites
    )


def test_missing_samples_in_metadata():
    metadata = DATASETS["gfap"].metadata_df()
    metadata["Sample"] = "Different_" + metadata["Sample"]
    with pytest.raises(
        ValueError,
        match="The following samples from the evidence file are missing in the metadata",
    ):
        preprocess_max_quant(
            DATASETS["gfap"].evidence_df(),
            protein("gfap"),
            metadata_df=metadata,
            metadata_column="Group",
        )


def test_empty_metadata():
    metadata = DATASETS["gfap"].metadata_df().iloc[0:0]
    with pytest.raises(
        ValueError,
        match="The following samples from the evidence file are missing in the metadata",
    ):
        preprocess_max_quant(
            DATASETS["gfap"].evidence_df(),
            protein("gfap"),
            metadata_df=metadata,
            metadata_column="Group",
        )


def test_missing_metadata_column():
    with pytest.raises(
        ValueError,
        match="Metadata column 'Nope' not found in metadata DataFrame columns",
    ):
        preprocess_max_quant(
            DATASETS["gfap"].evidence_df(),
            protein("gfap"),
            metadata_df=DATASETS["gfap"].metadata_df(),
            metadata_column="Nope",
        )


def test_protein_not_in_evidence():
    wrong = Protein.from_fasta(GFAP_DIR / "wrong.fasta")
    with pytest.raises(
        ValueError,
        match="No matching isoform IDs found between the uploaded evidence file and the fasta file.",
    ):
        preprocess_max_quant(DATASETS["gfap"].evidence_df(), wrong)


# Result files


def test_result_csv_round_trip(tmp_path):
    for name in ("gfap_extended", "tau_5_8"):
        original = result(name)
        read = PreprocessingResult.read_csv(*original.write_csv(tmp_path / name))
        pd.testing.assert_series_equal(
            read.sample_groups, original.sample_groups, check_names=False
        )
        pd.testing.assert_frame_equal(read.modifications, original.modifications)
        pd.testing.assert_frame_equal(read.cleavages, original.cleavages)


def test_result_csv_round_trip_without_groups(tmp_path):
    original = result("gfap", with_groups=False)
    read = PreprocessingResult.read_csv(*original.write_csv(tmp_path / "result"))
    assert read.sample_groups.isna().all()
    assert read.groups == []
    pd.testing.assert_frame_equal(read.modifications, original.modifications)


def test_tau_isoform_specific_peptides():
    # Peptides that only exist in the isoform without exon 10 are located through the alignment
    sites = result("tau_5_8").modification_sites
    assert ModificationSite("GlyGly", "K", SequencePosition(274)) in sites
    assert not [
        site
        for site in sites
        if site.position.position == 305 and site.amino_acid == "K"
    ]
    assert TAU_DIR.exists()
