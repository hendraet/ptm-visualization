"""The configuration modules and the command line interface."""

from pathlib import Path

import pytest

from protein_sequencing import config
from protein_sequencing.__main__ import main
from protein_sequencing.plotting.style import Orientation, Side
from protein_sequencing.preprocessing import PreprocessingResult
from tests.conftest import GFAP_DIR, result

CONFIGS = Path(__file__).parent.parent / "configs"


def test_default_config():
    general = config.load_module("configs.default_config")
    style = config.plot_style(
        general, config.load_module("configs.default_bar").MODIFICATIONS_GROUP
    )
    assert (style.length, style.depth, style.font_size) == (1200, 1000, 12)
    assert style.orientation == Orientation.HORIZONTAL
    assert style.modifications["Phospho"].amino_acids == ("S", "T", "Y")
    assert style.modifications["Deamidated"].side == Side.B
    assert style.modifications["Phospho"].side == Side.A
    assert len(config.regions_from_config(general)) == 11


def test_details_config():
    details = config.details_config(config.load_module("configs.max_quant_details"))
    assert [group.name for group in details.groups] == ["Clean", "Old", "Exon"]
    assert details.ptm_side == Side.A
    assert details.ptm_scale.high == "#01665E"


@pytest.mark.parametrize(
    "file", sorted(CONFIGS.glob("*.py")), ids=lambda path: path.name
)
def test_all_configs_load(file):
    module = config.load_module(file)
    if hasattr(module, "MODIFICATIONS"):
        config.plot_style(module)
    config.overview_config(module)
    config.bar_config(module)
    config.details_config(module)


def test_preprocess_and_plot(tmp_path):
    prefix = tmp_path / "gfap"
    main(
        [
            "preprocess",
            "maxquant",
            "-f",
            str(GFAP_DIR / "uniprotkb_P14136.fasta"),
            "-i",
            str(GFAP_DIR / "evidence_df.csv"),
            "-m",
            str(GFAP_DIR / "metadata_df.csv"),
            "-o",
            str(prefix),
        ]
    )
    written = PreprocessingResult.read_csv(
        f"{prefix}_mods.csv", f"{prefix}_cleavages.csv"
    )
    assert written.modification_sites == result("gfap").modification_sites

    details_config = tmp_path / "details.py"
    details_config.write_text(
        'GROUPS = {"clean": (["clean"], "#4DAF4A"), "old": (["old"], "#17DFFF")}\n'
    )
    bar_config = tmp_path / "bar.py"
    bar_config.write_text(
        'BAR_GROUPS = {"clean": "clean", "old": "old"}\nMODIFICATIONS_GROUP = {"Phospho": "A", "GG": "B"}\n'
    )
    for plot, extra in (
        ("overview", []),
        ("bar", ["-pc", str(bar_config)]),
        ("details", ["-pc", str(details_config)]),
    ):
        output = tmp_path / f"{plot}.html"
        main(
            [
                "plot",
                plot,
                "-f",
                str(GFAP_DIR / "uniprotkb_P14136.fasta"),
                "-r",
                str(prefix),
                "--regions-file",
                str(GFAP_DIR / "regions.csv"),
                "-o",
                str(output),
                *extra,
            ]
        )
        assert output.stat().st_size > 0
