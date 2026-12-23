"""Write the made-up intervals of the large file comparison.

Usage: python intervals.py MOUSE.bam OUT_DIR

MOUSE.bam is any of the NF-YA files. Only its chromosome names and lengths are used.
The SHA-256 sums of the three files are in reports/bam/.
"""

import random
import sys
from pathlib import Path

from csawpy._bam import BamFile

WIDTHS = (1, 300, 2000, 50000)
HUMAN = {"chr1": 248956422, "chr2": 242193529}


def regions(rng, sizes, n):
    rows = []
    for chrom, size in sizes.items():
        for _ in range(n):
            start = rng.randrange(size - 100_000)
            rows.append((chrom, start, start + rng.choice(WIDTHS)))
    rng.shuffle(rows)
    return rows


def write(path, rows):
    lines = [f"{chrom}\t{start}\t{end}\n" for chrom, start, end in rows]
    path.write_text("".join(lines), newline="\n")


def main():
    bam, out = BamFile(sys.argv[1]), Path(sys.argv[2])
    mouse = dict(zip(bam.names, bam.sizes, strict=True))
    main_chroms = {c: n for c, n in mouse.items() if len(c) < 6 and n > 1_000_000}
    write(out / "mm-regions.bed", regions(random.Random(1), main_chroms, 5000))
    write(out / "hg-regions.bed", regions(random.Random(2), HUMAN, 20000))
    # A blacklist with 20 kb in every megabase.
    discard = [
        (chrom, start, start + 20_000)
        for chrom, size in mouse.items()
        for start in range(3_000_000, size, 1_000_000)
    ]
    write(out / "mm-discard.bed", discard)


if __name__ == "__main__":
    main()
