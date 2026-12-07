# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Commands

All commands run from the repo root (modules use absolute `protein_sequencing.*` / `tests.*` imports).

- Install deps: `poetry install`; make Clustal Omega executable once: `chmod +x protein_sequencing/clustal-omega/clustalo-1.2.4-Ubuntu-x86_64`
- Tests: `python -m pytest tests`; single test: `python -m pytest tests/test_plots.py::test_name`
- Preprocess: `python -m protein_sequencing preprocess {maxquant,msfragger,proteinpilot,mascot} -f FASTA -i INPUT -o PREFIX`
- Plot: `python -m protein_sequencing plot {overview,bar,details} -f FASTA -r PREFIX [-c CONFIG] [-pc PLOT_CONFIG] [--regions-file CSV] -o out.png|.html`
- Regenerate fixtures after an intended preprocessing change: `python -m tests.regenerate_expected_results`, then review the diff
- Format: `python -m isort --profile black protein_sequencing tests && python -m black protein_sequencing tests`

## Architecture

A two-stage pipeline with a typed API (used directly by PROTzilla, `backend/protzilla/data_analysis/ptm_visualization/`).

**Protein model** (`protein.py`, `alignment.py`): `Protein.from_fasta` reads all isoforms, aligns them with the bundled
Clustal Omega (`alignment.align`), moves gaps to where they maximise identity with the longest isoform
(`shift_gaps`), and finds at most one alternative exon (two variants of equal position, a substitution in the
alignment). Positions are `SequencePosition(position, Segment)`: GENERAL positions are numbered in the longest isoform,
EXON_1/EXON_2 positions in the isoforms of the respective variant. `Protein.locate` maps an isoform index to it.

**Regions** (`regions.py`): `Region(name, end, group, short_name)`; `region_spans` validates them against the protein
and splits them per segment.

**Preprocessing** (`preprocessing/`): each search engine parser emits `PeptideObservation`s; `core.build_result` turns
them into a `PreprocessingResult` (sample groups, boolean modification matrix, cleavage frequency matrix with
`ModificationSite` / `CleavageSite` columns), which reads and writes the CSV format the plots and PROTzilla share.

**Plotting** (`plotting/`): all three plots draw on a `Canvas` in a logical frame — `u` along the sequence, `v` across
it, side A at +v — which maps to horizontal or vertical figures, so layout code never branches on orientation.
`SequenceTrack` maps positions to `u`. Labels are spread with isotonic regression (`label_placement.spread`) or put on
levels (`assign_line_levels`, `stagger`). Text is measured with Helvetica metrics (`text.py`, within 1 px of Kaleido).
Figures that cannot fit their content raise `PlotTooSmallError` instead of drawing overlapping elements. Plots return a
`PlotResult(figure, warnings, plotted_sites)`.

**Configuration** (`config.py`): converts the legacy Python config modules in `configs/` (`default_config`,
`default_{overview,bar,details}`, `max_quant_*`) to `PlotStyle`, `OverviewConfig`, `BarConfig` and `DetailsConfig`.

## Testing

- `test_plots.py` renders every plot for every dataset, orientation and several sizes and checks readability
  geometrically (`tests/geometry.py`: nothing out of bounds, no overlapping text, no crossing leader lines).
- `test_preprocessing.py` compares MaxQuant results with `tests/test_data/*/expected_*.csv` and checks every site
  against the FASTA; synthetic proteins cover cleavage numbering and denominators.
- `test_protein.py`, `test_layout.py`, `test_parsers.py`, `test_cli.py` cover alignment/exons, regions/track/label
  placement, the other search engines and the configuration/CLI.
