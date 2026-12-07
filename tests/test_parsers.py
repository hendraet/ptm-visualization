"""The parsers of MSFragger, ProteinPilot and Mascot output, on small synthetic files."""

import pytest
from openpyxl import Workbook

from protein_sequencing.preprocessing import (
    CleavageSite,
    ProteinPilotSettings,
    SampleGroups,
    preprocess_mascot,
    preprocess_ms_fragger,
    preprocess_protein_pilot,
    read_groups_csv,
)
from protein_sequencing.preprocessing.mascot import parse_modification_positions
from protein_sequencing.preprocessing.ms_fragger import DEFAULT_MODIFICATION_MASSES
from protein_sequencing.preprocessing.ms_fragger import (
    parse_modified_sequence as parse_ms_fragger,
)
from protein_sequencing.preprocessing.protein_pilot import parse_modifications
from protein_sequencing.protein import Protein, SequencePosition
from tests.test_preprocessing import SEQUENCE, peptide
from tests.test_protein import write_fasta


@pytest.fixture(scope="module")
def simple(tmp_path_factory) -> Protein:
    return Protein.from_fasta(
        write_fasta(tmp_path_factory.mktemp("fasta"), ("Q00001", SEQUENCE))
    )


GROUPS = SampleGroups({"a": "CTR", "b": "AD"}, replicate_of={"b_rep": "b"})


def test_read_groups_csv(tmp_path):
    groups_file = tmp_path / "groups.csv"
    groups_file.write_text("file_name,group_name,replicate\na,CTR,\nb,AD,b_rep\n")
    groups = read_groups_csv(groups_file)
    assert groups == GROUPS
    assert groups.sample_of("b_rep") == "b"
    with pytest.raises(ValueError, match="not listed in the groups file"):
        groups.group_of("c")
    groups_file.write_text("file,group\n")
    with pytest.raises(ValueError, match="missing the column"):
        read_groups_csv(groups_file)


# MSFragger


@pytest.mark.parametrize(
    "modified, expected",
    [
        ("n[42.0106]AS[79.9663]K", [("Acetyl", 0), ("Phospho", 2)]),
        ("AS[79.9663]M[15.9949]K", [("Phospho", 2)]),
        ("ASKc[79.9663]", []),
        ("ASK", []),
    ],
)
def test_parse_ms_fragger(modified, expected):
    assert parse_ms_fragger(modified, DEFAULT_MODIFICATION_MASSES) == expected


def test_ms_fragger(tmp_path, simple):
    table = tmp_path / "combined_modified_peptide.tsv"
    rows = [
        [
            "Peptide Sequence",
            "Modified Sequence",
            "Protein ID",
            "a Intensity",
            "b Intensity",
            "b_rep Intensity",
            "a MaxLFQ Intensity",
        ],
        [peptide(4, 9), f"S[79.9663]{peptide(5, 9)}", "Q00001", "100", "0", "0", "5"],
        [peptide(6, 9), peptide(6, 9), "Q00001", "0", "0", "10", "5"],
        [peptide(6, 9), peptide(6, 9), "P99999", "10", "10", "10", "5"],
    ]
    table.write_text("\n".join("\t".join(row) for row in rows))
    built = preprocess_ms_fragger(table, simple, GROUPS)
    assert built.sample_groups.to_dict() == {"a": "CTR", "b": "AD"}
    assert [site.label for site in built.modification_sites] == ["S4"]
    assert built.modifications.iloc[:, 0].tolist() == [True, False]
    # Cleavages no longer depend on the peptide carrying a modification: the unmodified peptide of b_rep (merged into
    # b) starts after K5, which is tryptic, and ends with R9, so only the cut after G3 of sample a is found
    assert built.cleavage_sites == [CleavageSite(3, 3)]


def test_ms_fragger_wrong_protein(tmp_path, simple):
    table = tmp_path / "combined_modified_peptide.tsv"
    table.write_text(
        "Peptide Sequence\tModified Sequence\tProtein ID\ta Intensity\nASK\tASK\tP99999\t1\n"
    )
    with pytest.raises(ValueError, match="No matching isoform IDs"):
        preprocess_ms_fragger(table, simple)


# ProteinPilot


def protein_pilot_export(path, peptides: list[tuple[float, str, str, str]]) -> None:
    workbook = Workbook()
    fdr = workbook.active
    fdr.title = "Distinct Peptide Level Data"
    fdr.append(["Peptide level FDR"])
    fdr.append(["Fit Confidence Threshold", "Fit Global FDR", "Fit Local FDR"])
    fdr.append([0.99, 0.01, 0.05])
    fdr.append([0.95, 0.05, 0.2])
    fdr.append([0.90, 0.2, 0.5])
    summary = workbook.create_sheet("Peptide Summary")
    summary.append(
        ["N", "Conf", "Sequence", "Modifications", "ProteinModifications", "Accessions"]
    )
    for row in peptides:
        summary.append([1, *row])
    workbook.save(path)


def test_parse_protein_pilot_modifications():
    assert parse_modifications("Phospho(S)@5; Oxidation(M)@2; Acetyl@N-term") == [
        ("Phospho", 5),
        ("Oxidation", 2),
    ]
    assert parse_modifications("") == []


def test_protein_pilot(tmp_path, simple):
    exports = tmp_path / "exports"
    exports.mkdir()
    protein_pilot_export(
        exports / "a",
        [
            (99.5, peptide(4, 9), "Phospho(S)@1", "", "sp|Q00001|TEST_HUMAN"),
            # Not confident enough: the first threshold with a global FDR above 0.1 is 90%
            (80.0, peptide(6, 9), "Phospho(T)@3", "", "sp|Q00001|TEST_HUMAN"),
            (99.5, peptide(6, 9), "Phospho(T)@3", "", "sp|P99999|OTHER_HUMAN"),
        ],
    )
    exports.joinpath("a").rename(exports / "a.xlsx")
    protein_pilot_export(exports / "b.xlsx", [(99.5, peptide(6, 9), "", "", "Q00001")])
    built = preprocess_protein_pilot(
        exports, simple, SampleGroups({"a.xlsx": "CTR", "b.xlsx": "AD"}, {})
    )
    assert [site.label for site in built.modification_sites] == ["S4"]
    assert built.sample_groups.to_dict() == {"a.xlsx": "CTR", "b.xlsx": "AD"}
    only_protein_modifications = preprocess_protein_pilot(
        exports, simple, settings=ProteinPilotSettings(protein_modifications_only=True)
    )
    assert only_protein_modifications.modification_sites == []


# Mascot

MASCOT_EXPORT = """\
"Search title","test"
----------------------------------------
"Variable modifications"
Identifier,Name,Delta,Neutral loss(es)
1,"Phospho (ST)",79.966331
2,"Oxidation (M)",15.994915
----------------------------------------
"Protein hits"
prot_hit_num,prot_acc,pep_seq,pep_var_mod_pos
1,"sp|Q00001|TEST_HUMAN",{first},"0.100000.0"
1,"Q00001",{second},"0.0010.0"
2,"P99999",{first},"0.100000.0"
----------------------------------------
"""


def test_parse_mascot_positions():
    assert parse_modification_positions("0.1020.0", {1: "Phospho", 2: "Oxidation"}) == [
        ("Phospho", 1),
        ("Oxidation", 3),
    ]
    assert parse_modification_positions("garbage", {1: "Phospho"}) == []


def test_mascot(tmp_path, simple):
    exports = tmp_path / "exports"
    exports.mkdir()
    (exports / "a.csv").write_text(
        MASCOT_EXPORT.format(first=peptide(4, 9), second=peptide(6, 9))
    )
    built = preprocess_mascot(exports, simple)
    assert [site.position for site in built.modification_sites] == [
        SequencePosition(4),
        SequencePosition(8),
    ]
    # Mascot exports are only used for modifications
    assert built.cleavage_sites == []
