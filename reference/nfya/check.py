"""Optional input check on mm10 chromosome 19. Requires samtools, fits no model."""

import argparse
import hashlib
import re
import subprocess
from pathlib import Path

import pandas as pd

from csawpy import count_windows, filter_windows, sliding_windows

SAMPLES = ["SRR074398", "SRR074399", "SRR074417", "SRR074418"]
LENGTH = 61_431_566
SPAN = re.compile(r"(\d+)[MDN=X]")


def fragment(pos, cigar, reverse):
    # SAM POS is one-based. Extend from the aligned 5' base towards the 3' end.
    left = pos - 1
    if reverse:
        end = left + sum(map(int, SPAN.findall(cigar)))
        return end - 110, end
    return left, left + 110


def clip(start, end):
    # csaw windowCounts truncates extended fragments at chromosome ends.
    return max(start, 0), min(end, LENGTH)


def read_fragments(bam):
    header = subprocess.check_output(["samtools", "view", "-H", bam], text=True)
    if f"@SQ\tSN:chr19\tLN:{LENGTH}" not in header.splitlines():
        raise ValueError("Unexpected chromosome dictionary")
    command = ["samtools", "view", "-F", "3844", "-q", "20", bam, "chr19"]
    rows = []
    with subprocess.Popen(command, stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            _, flag, chrom, pos, _, cigar, _ = line.split("\t", 6)
            if chrom != "chr19" or int(flag) & 1:
                raise ValueError("Expected single-end chr19 alignments")
            rows.append((chrom, *clip(*fragment(int(pos), cigar, int(flag) & 16))))
    if proc.returncode:
        raise subprocess.CalledProcessError(proc.returncode, command)
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def prepare(root):
    if fragment(1, "30M", False) != (0, 110) or fragment(81, "2S10M1I2D18M", True) != (
        0,
        110,
    ):
        raise ValueError("Incorrect coordinate conversion")
    if clip(-80, 30) != (0, 30) or clip(LENGTH - 30, LENGTH + 80) != (
        LENGTH - 30,
        LENGTH,
    ):
        raise ValueError("Incorrect clipping at chromosome ends")
    manifest = Path(__file__).with_name("sha256.txt").read_text().splitlines()
    for line in manifest:
        digest, name = line.split()
        with (root / name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
                raise ValueError(f"Bad digest for {name}")
    fragments = {s: read_fragments(root / f"{s}.bam") for s in SAMPLES}
    sizes = [len(f) for f in fragments.values()]
    windows = sliding_windows({"chr19": LENGTH}, width=150, spacing=50)
    bins = sliding_windows({"chr19": LENGTH}, width=10000, spacing=10000)
    counts = count_windows(windows, fragments)
    background = count_windows(bins, fragments)
    if list(counts) != SAMPLES or list(background) != SAMPLES:
        raise ValueError("Incorrect sample order")
    if (
        bins.start.iloc[0] != 0
        or bins.end.iloc[-1] != 61430000
        or not (background.sum() > 0).all()
    ):
        raise ValueError("Invalid background bins")
    keep = filter_windows(counts, sizes, min_cpm=20, min_samples=2)
    if sizes != [318901, 302174, 406345, 481115] or counts.shape != (1228629, 4):
        raise ValueError("Unexpected chromosome coverage")
    if background.shape != (6143, 4) or keep.sum() != 2111:
        raise ValueError("Background or filtering changed")
    print(sizes, counts.shape, background.shape, keep.sum())
    return windows.loc[keep].join(counts.loc[keep]), bins.join(background)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    windows, bins = prepare(args.root)
    windows.to_csv(args.root / "windows.csv", index=False)
    bins.to_csv(args.root / "bins.csv", index=False)
