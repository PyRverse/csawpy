"""Write the synthetic BAM files of this directory.

Run ``python reference/bam/simulate.py`` and then ``Rscript generate.R``. All reads
are random. They include every read and pair that csaw treats in a special way.
"""

import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tests"))

from bam_writer import cigar_width, record, sort_key, write_bam  # noqa: E402

CHROMS = {"chr2": 5000, "chr10": 1200, "chrEmpty": 700, "chr1": 300}
SIZES = list(CHROMS.values())
USED = (0, 1, 3)
QUALITIES = (0, 9, 10, 11, 30, 60, 255)


def cigar(rng):
    if rng.random() < 0.5:
        return f"{rng.randint(5, 40)}M"
    parts = [f"{rng.randint(1, 5)}H"] if rng.random() < 0.3 else []
    if rng.random() < 0.5:
        parts.append(f"{rng.randint(1, 9)}S")
    for _ in range(rng.randint(1, 4)):
        parts.append(f"{rng.randint(1, 20)}{rng.choice('M=X')}")
        if rng.random() < 0.8:
            parts.append(f"{rng.randint(1, 9)}{rng.choice('DNIP')}")
    parts.append(f"{rng.randint(1, 20)}M")
    return "".join(parts)


def single_reads(rng, n):
    for i in range(n):
        tid = rng.choice((0, 0, 0, 1, 3))
        flag = 16 * rng.randint(0, 1)
        for bit, chance in ((1024, 0.2), (256, 0.05), (2048, 0.05), (512, 0.05)):
            if rng.random() < chance:
                flag |= bit
        pos = rng.randrange(SIZES[tid])
        yield record(f"s{i}", flag, tid, pos, rng.choice(QUALITIES), cigar(rng))


def end(rng, tid, pos):
    return {
        "tid": tid,
        "pos": min(max(0, pos), SIZES[tid] - 1),
        "reverse": rng.randint(0, 1),
        "mapq": rng.choice(QUALITIES),
        "duplicate": rng.random() < 0.15,
        "cigar": cigar(rng),
    }


def paired_reads(rng, n):
    for i in range(n):
        name = f"p{i}" + "x" * rng.choice((0, 0, 3, 11, 40))
        if i % 97 == 0:
            name = name.ljust(254, "y")
        tid = rng.choice((0, 0, 0, 1, 3))
        one = end(rng, tid, rng.randrange(SIZES[tid]))
        other = one["tid"] if rng.random() < 0.93 else rng.choice(USED)
        apart = 0 if rng.random() < 0.15 else rng.randint(-60, 600)
        two = end(rng, other, one["pos"] + apart)
        if rng.random() < 0.8:  # most real pairs face each other
            one["reverse"], two["reverse"] = (0, 1) if apart >= 0 else (1, 0)
        ends = [one, two]
        numbers = (64, 128) if rng.random() < 0.5 else (128, 64)
        for k in (0, 1):
            me, mate = ends[k], ends[1 - k]
            flag = 1 | numbers[k] | 16 * me["reverse"] | 32 * mate["reverse"]
            flag |= 1024 * me["duplicate"]
            pos, mapq, text, mate_pos = me["pos"], me["mapq"], me["cigar"], mate["pos"]
            odd = rng.random()
            if odd < 0.03:
                flag ^= 32  # wrong strand of the mate
            elif odd < 0.06:
                mate_pos = max(0, mate_pos + rng.randint(-5, 5))
            elif odd < 0.08:
                continue  # the mate is not in the file
            elif odd < 0.10:
                flag |= 8  # the mate is said to be unmapped
            elif odd < 0.12:
                flag, mapq, text = flag | 4, 0, ""  # unmapped, placed at a position
            elif odd < 0.14:
                flag |= rng.choice((256, 2048))
            elif odd < 0.16:
                flag &= ~(1 | 64 | 128 | 32)  # not marked as paired
            yield record(name, flag, me["tid"], pos, mapq, text, mate["tid"], mate_pos)
        if rng.random() < 0.05:  # an additional partial alignment
            pos, tid = one["pos"], one["tid"]
            yield record(name, 1 | 64 | 2048, tid, pos, 60, "20M", tid, pos)
        if rng.random() < 0.04:  # a second pair with the same name and place
            for k in (0, 1):
                me, mate = ends[k], ends[1 - k]
                flag = 1 | numbers[k] | 16 * me["reverse"] | 32 * mate["reverse"]
                place = mate["tid"], mate["pos"]
                yield record(name, flag, me["tid"], me["pos"], 60, "15M", *place)
        if rng.random() < 0.03:  # neither read has a position
            yield record(name + "u", 77, -1, -1, 0, "")
            yield record(name + "u", 141, -1, -1, 0, "")


def edge_reads():
    """Mean lengths of 10.5 and 11.5, and reads of no length around an interval."""
    for tid, lengths in ((0, (10, 11)), (1, (11, 12))):
        for i, length in enumerate(lengths):
            yield record(f"h{tid}{i}", 0, tid, 100 * i, 30, f"{length}M")
    # The first interval on chr1 in discard.csv is 2-56. The next one starts at 85.
    for pos in (1, 2, 55, 56):
        yield record(f"z{pos}", 4, 3, pos, 0, "")


def main():
    for name, seed, block_size, kind in (
        ("single-a", 1, 900, single_reads),
        ("single-b", 2, 65280, single_reads),
        ("paired-a", 3, 700, paired_reads),
        ("paired-b", 4, 65280, paired_reads),
    ):
        rng = random.Random(seed)
        reads = sorted(kind(rng, 900), key=sort_key)
        write_bam(HERE / f"{name}.bam", CHROMS, reads, block_size, 9, index=None)

    write_bam(HERE / "edges.bam", CHROMS, list(edge_reads()), 200, 9, index=None)

    rng = random.Random(5)
    rows = ["chrom,start,end"]
    for tid, chrom in enumerate(CHROMS):
        for _ in range(6):
            start = rng.randrange(SIZES[tid] - 20)
            stop = min(SIZES[tid], start + rng.randint(1, 200))
            rows.append(f"{chrom},{start},{stop}")
    # Two intervals side by side are not one interval.
    rows += ["chr2,100,150", "chr2,150,220", "elsewhere,0,50"]
    (HERE / "discard.csv").write_text("\n".join(rows) + "\n", newline="\n")
    assert cigar_width("5H3S10M2D4I1N5=1X") == 19


if __name__ == "__main__":
    main()
