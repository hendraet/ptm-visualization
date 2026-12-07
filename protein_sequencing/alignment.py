"""Multiple sequence alignment of protein isoforms with the bundled Clustal Omega binaries."""

import subprocess
import sys
import tempfile
from pathlib import Path

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

CLUSTAL_OMEGA_DIR = Path(__file__).parent / "clustal-omega"
_CLUSTAL_OMEGA_BINARIES = {
    "linux": CLUSTAL_OMEGA_DIR / "clustalo-1.2.4-Ubuntu-x86_64",
    "darwin": CLUSTAL_OMEGA_DIR / "clustal-omega-1.2.3-macosx",
    "win32": CLUSTAL_OMEGA_DIR / "clustal-omega-1.2.2-win64" / "clustalo.exe",
}


def clustal_omega_binary() -> Path:
    """Path of the Clustal Omega binary for the current platform."""
    platform = "linux" if sys.platform.startswith("linux") else sys.platform
    if platform not in _CLUSTAL_OMEGA_BINARIES:
        raise OSError(
            f"Clustal Omega is not bundled for the platform '{sys.platform}'."
        )
    binary = _CLUSTAL_OMEGA_BINARIES[platform]
    if not binary.exists():
        raise FileNotFoundError(f"The Clustal Omega binary is missing: {binary}")
    return binary


def align(records: list[SeqRecord]) -> dict[str, str]:
    """Align the given sequences and return the aligned sequence ("-" for gaps) per record id.

    A single sequence is its own alignment, so Clustal Omega is only run for two or more sequences.
    """
    if len(records) == 1:
        return {records[0].id: str(records[0].seq)}

    with tempfile.TemporaryDirectory() as tmp_dir:
        input_file = Path(tmp_dir) / "input.fasta"
        output_file = Path(tmp_dir) / "aligned.fasta"
        SeqIO.write(records, input_file, "fasta")
        subprocess.run(
            [
                str(clustal_omega_binary()),
                f"--infile={input_file}",
                f"--outfile={output_file}",
                "--outfmt=fasta",
                "--iter=0",
                "--force",
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        return {
            record.id: str(record.seq) for record in SeqIO.parse(output_file, "fasta")
        }


def shift_gaps(aligned: str, reference: str) -> str:
    """Move the gaps of an aligned sequence so that it matches the aligned reference in as many columns as possible.

    Aligners place a gap arbitrarily when the residue next to it matches equally well (or almost as well) on both of
    its sides. E.g. Clustal Omega aligns the exon skipping isoform of TAU as GGG-----KVQIV, which puts the K of the
    junction under the S at the end of the skipped exon instead of under the K before it. A gap is moved by one column
    whenever this turns a mismatch into a match, until no move improves the alignment any more.
    """
    sequence = list(aligned)
    improved = True
    while improved:
        improved = False
        column = 0
        while column < len(sequence):
            if sequence[column] != "-":
                column += 1
                continue
            start = column
            while column < len(sequence) and sequence[column] == "-":
                column += 1
            end = column  # the gap covers [start, end)
            # Move the residue before the gap to its end
            if (
                start > 0
                and sequence[start - 1] != reference[start - 1]
                and sequence[start - 1] == reference[end - 1]
            ):
                sequence[end - 1], sequence[start - 1] = sequence[start - 1], "-"
                improved = True
            # Move the residue after the gap to its start
            elif (
                end < len(sequence)
                and sequence[end] != reference[end]
                and sequence[end] == reference[start]
            ):
                sequence[start], sequence[end] = sequence[end], "-"
                improved = True
    return "".join(sequence)
