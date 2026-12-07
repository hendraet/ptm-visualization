# ptm-visualization

Visualizes post-translational modifications (PTMs) and proteolytic cleavages found by mass spectrometry on the
sequence of a protein, including an alternative exon. Three plots are available:

- **overview**: every detected modification site, labelled along the sequence
- **bar**: per sample group, the fraction of samples in which each site was detected
- **details**: heatmaps of the detection frequency of modification and cleavage sites per sample group, grouped by
  sequence region

The package is also used by [PROTzilla](https://github.com/cschlaffner/PROTzilla).

## Setup

1. Check out the repository and change into it.
1. Install the dependencies with `poetry install`.
1. Make the bundled Clustal Omega binary executable (Linux, once):
   `chmod +x protein_sequencing/clustal-omega/clustalo-1.2.4-Ubuntu-x86_64`

## Usage

Both steps are run from the repository root.

**1. Preprocess** the output of a search engine into two CSV files, `PREFIX_mods.csv` and `PREFIX_cleavages.csv`:

```bash
python -m protein_sequencing preprocess maxquant -f protein.fasta -i evidence.txt -m metadata.csv --metadata-column Group -o output/result
python -m protein_sequencing preprocess msfragger -f protein.fasta -i combined_modified_peptide.tsv -g groups.csv -o output/result
python -m protein_sequencing preprocess proteinpilot -f protein.fasta -i exports/ -g groups.csv -o output/result
python -m protein_sequencing preprocess mascot -f protein.fasta -i exports/ -g groups.csv -o output/result
```

The FASTA file contains all isoforms of one protein, ideally in UniProt format. `groups.csv` has the columns
`file_name`, `group_name` and optionally `replicate` (the sample a technical replicate belongs to).

**2. Plot** the result:

```bash
python -m protein_sequencing plot details -f protein.fasta -r output/result -c configs.default_config -pc configs.default_details -o details.png
```

The plot type is `overview`, `bar` or `details`. The output can be an image (`.png`, `.svg`, `.pdf`) or `.html`.
The regions of the protein come from `REGIONS` in the general configuration or from a CSV file passed with
`--regions-file` (columns `name`, `region_end`, `group`, `short_name`). Use `-h` for all options.

## Semantics

- **Positions** are numbered in the longest isoform (suffix `general`). Positions within an alternative exon are
  numbered in an isoform containing the respective variant and carry the suffix `exon1` or `exon2`.
- **Modifications** are counted per sample: a site is detected in a sample if any confident peptide of that sample
  carries it (MaxQuant: PEP below 0.01).
- **Cleavages** are non-tryptic peptide termini, taken from all identified peptides. A cleavage is numbered by the
  residue before the cut (P1) at both termini; the termini of the protein itself are not cleavages, removal of the
  initiator methionine is a cleavage after residue 1. Neighbouring cleavage positions are merged into ranges.
- **Frequencies** are the fraction of the samples of a group in which a site was detected. All samples in which the
  protein was measured count, including those without any modification.

## Development

```bash
python -m pytest tests                         # all tests
python -m tests.regenerate_expected_results    # after an intended change of the preprocessing results
```

Review the diff of the regenerated `tests/test_data/*/expected_*.csv` files before committing them.
