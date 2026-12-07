"""Command line interface.

Preprocess the output of a search engine into the modification and cleavage sites of a protein:

    python -m protein_sequencing preprocess maxquant -f protein.fasta -i evidence.txt -m metadata.csv -o output/result
    python -m protein_sequencing preprocess msfragger -f protein.fasta -i combined_modified_peptide.tsv -g groups.csv -o output/result
    python -m protein_sequencing preprocess proteinpilot -f protein.fasta -i exports/ -g groups.csv -o output/result
    python -m protein_sequencing preprocess mascot -f protein.fasta -i exports/ -g groups.csv -o output/result

This writes output/result_mods.csv and output/result_cleavages.csv, which the plots read:

    python -m protein_sequencing plot overview -f protein.fasta -r output/result -o output/overview.png
    python -m protein_sequencing plot bar -f protein.fasta -r output/result -c configs.default_config -pc configs.default_bar -o output/bar.html

The plot settings are taken from configuration modules (see config.py); the regions of the protein from the REGIONS of
the configuration or from a regions CSV file given with --regions-file.
"""

import argparse
from pathlib import Path

import pandas as pd

from protein_sequencing import config as configuration
from protein_sequencing.plotting.bar import create_bar_plot
from protein_sequencing.plotting.details import create_details_plot
from protein_sequencing.plotting.overview import create_overview_plot
from protein_sequencing.preprocessing import (
    DEFAULT_PEP_THRESHOLD,
    PreprocessingResult,
    ProteinPilotSettings,
    preprocess_mascot,
    preprocess_max_quant,
    preprocess_ms_fragger,
    preprocess_protein_pilot,
    read_groups_csv,
)
from protein_sequencing.protein import DEFAULT_MIN_EXON_LENGTH, Protein
from protein_sequencing.regions import read_regions_csv, region_spans

DEFAULT_CONFIG = "configs.default_config"
DEFAULT_PLOT_CONFIGS = {
    "overview": "configs.default_overview",
    "bar": "configs.default_bar",
    "details": "configs.default_details",
}


def preprocess(args: argparse.Namespace) -> None:
    protein = Protein.from_fasta(args.fasta, args.min_exon_length)
    groups = read_groups_csv(args.groups) if getattr(args, "groups", None) else None
    if args.tool == "maxquant":
        metadata = pd.read_csv(args.metadata) if args.metadata else None
        result = preprocess_max_quant(
            pd.read_csv(args.input, sep="\t"),
            protein,
            pep_threshold=args.pep_threshold,
            metadata_df=metadata,
            metadata_column=args.metadata_column if metadata is not None else None,
        )
    elif args.tool == "msfragger":
        result = preprocess_ms_fragger(args.input, protein, groups)
    elif args.tool == "proteinpilot":
        settings = ProteinPilotSettings(
            fdr_threshold=args.fdr_threshold,
            global_fdr=not args.local_fdr,
            protein_modifications_only=args.protein_modifications_only,
        )
        result = preprocess_protein_pilot(args.input, protein, groups, settings)
    else:
        result = preprocess_mascot(args.input, protein, groups)
    for file in result.write_csv(args.output):
        print(f"Wrote {file}")


def plot(args: argparse.Namespace) -> None:
    config = configuration.load_module(args.config)
    plot_config = configuration.load_module(
        args.plot_config or DEFAULT_PLOT_CONFIGS[args.plot]
    )
    protein = Protein.from_fasta(args.fasta, configuration.min_exon_length(config))
    regions = (
        read_regions_csv(args.regions_file)
        if args.regions_file
        else configuration.regions_from_config(config)
    )
    spans = region_spans(regions, protein)
    result = PreprocessingResult.read_csv(
        f"{args.result}_mods.csv", f"{args.result}_cleavages.csv"
    )
    style = configuration.plot_style(
        config, getattr(plot_config, "MODIFICATIONS_GROUP", None)
    )

    if args.plot == "overview":
        plot_result = create_overview_plot(
            protein, spans, result, style, configuration.overview_config(plot_config)
        )
    elif args.plot == "bar":
        plot_result = create_bar_plot(
            protein, spans, result, style, configuration.bar_config(plot_config)
        )
    else:
        plot_result = create_details_plot(
            protein, spans, result, style, configuration.details_config(plot_config)
        )
    for warning in plot_result.warnings:
        print(f"Warning: {warning}")

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.suffix == ".html":
        plot_result.figure.write_html(output)
    else:
        plot_result.figure.write_image(output)
    print(f"Wrote {output}")


def parser() -> argparse.ArgumentParser:
    main = argparse.ArgumentParser(
        prog="python -m protein_sequencing", description=__doc__.split("\n\n")[0]
    )
    commands = main.add_subparsers(dest="command", required=True)

    pre = commands.add_parser(
        "preprocess", help="Extract the modification and cleavage sites of a protein."
    )
    tools = pre.add_subparsers(dest="tool", required=True)
    for tool, input_help in (
        ("maxquant", "MaxQuant evidence table (tab separated)"),
        ("msfragger", "FragPipe combined_modified_peptide.tsv"),
        ("proteinpilot", "Directory with one ProteinPilot .xlsx export per sample"),
        ("mascot", "Directory with one Mascot CSV export per sample"),
    ):
        tool_parser = tools.add_parser(tool)
        tool_parser.add_argument(
            "-f",
            "--fasta",
            required=True,
            help="FASTA file with all isoforms of the protein",
        )
        tool_parser.add_argument("-i", "--input", required=True, help=input_help)
        tool_parser.add_argument(
            "-o",
            "--output",
            default="output/result",
            help="Prefix of the result files, default: output/result",
        )
        tool_parser.add_argument(
            "--min-exon-length", type=int, default=DEFAULT_MIN_EXON_LENGTH
        )
        if tool == "maxquant":
            tool_parser.add_argument(
                "-m",
                "--metadata",
                help="CSV file with a Sample column and a group column",
            )
            tool_parser.add_argument(
                "--metadata-column",
                default="Group",
                help="Group column of the metadata",
            )
            tool_parser.add_argument(
                "--pep-threshold", type=float, default=DEFAULT_PEP_THRESHOLD
            )
        else:
            tool_parser.add_argument(
                "-g",
                "--groups",
                help="CSV file with the columns file_name and group_name",
            )
        if tool == "proteinpilot":
            tool_parser.add_argument(
                "--fdr-threshold",
                type=float,
                default=ProteinPilotSettings().fdr_threshold,
            )
            tool_parser.add_argument(
                "--local-fdr",
                action="store_true",
                help="Use the local instead of the global FDR",
            )
            tool_parser.add_argument(
                "--protein-modifications-only", action="store_true"
            )
    pre.set_defaults(handler=preprocess)

    plot_parser = commands.add_parser(
        "plot", help="Plot the result of the preprocessing."
    )
    plot_parser.add_argument("plot", choices=DEFAULT_PLOT_CONFIGS)
    plot_parser.add_argument(
        "-f",
        "--fasta",
        required=True,
        help="FASTA file with all isoforms of the protein",
    )
    plot_parser.add_argument(
        "-r",
        "--result",
        default="output/result",
        help="Prefix of the preprocessing result files",
    )
    plot_parser.add_argument(
        "-c",
        "--config",
        default=DEFAULT_CONFIG,
        help="General configuration module or file",
    )
    plot_parser.add_argument(
        "-pc", "--plot-config", help="Plot configuration module or file"
    )
    plot_parser.add_argument(
        "--regions-file",
        help="Regions CSV file, instead of the REGIONS of the configuration",
    )
    plot_parser.add_argument(
        "-o",
        "--output",
        required=True,
        help="Output file, an image (.png, .svg, .pdf) or .html",
    )
    plot_parser.set_defaults(handler=plot)
    return main


def main(argv: list[str] | None = None) -> None:
    args = parser().parse_args(argv)
    args.handler(args)


if __name__ == "__main__":
    main()
