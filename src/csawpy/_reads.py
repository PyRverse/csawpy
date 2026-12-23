"""Read filters and read pairing, following csaw 1.46.0.

The rules are adapted from csaw's readParam.R, single_reads.cpp, pair_reads.cpp,
intersector.cpp and internal_extract.R (Aaron Lun). See docs/provenance.md.
"""

from collections.abc import Sequence
from dataclasses import dataclass, field
from numbers import Real

import numpy as np
import pandas as pd

from ._bam import name_keys
from ._intervals import _intervals

_PAIRED, _MATE_UNMAPPED = 0x1, 0x8
_REVERSE, _MATE_REVERSE = 0x10, 0x20
_FIRST, _SECOND = 0x40, 0x80
_NOT_PRIMARY = 0x100 | 0x800  # secondary and supplementary alignments
_DUPLICATE = 0x400


def whole_number(value, name, least, most=None):
    """Return ``value`` as an int, or raise if it is not whole or out of range."""
    number = isinstance(value, Real) and not isinstance(value, bool)
    if not number or not float(value).is_integer():
        raise ValueError(f"{name} must be an integer")
    if value < least:
        raise ValueError(f"{name} must be at least {least}")
    if most is not None and value > most:
        raise ValueError(f"{name} must be at most {most}")
    return int(value)


@dataclass(frozen=True, eq=False)
class ReadParam:
    """Which reads to use. The names and defaults are those of csaw's readParam.

    pe
        "none" uses every read on its own, including both reads of a pair. "both"
        uses pairs as fragments. "first" and "second" use one read of each pair.
    max_frag
        Longest fragment in bases. Used with ``pe="both"`` only.
    dedup
        Leave out reads marked as duplicates. They must have been marked before.
    minq
        Leave out reads with a lower mapping quality. None uses all.
    forward
        True or False uses reads of the forward or reverse strand only. Not
        available with ``pe="both"``.
    restrict
        Chromosomes to use. None uses all.
    discard
        A blacklist DataFrame with ``chrom``, ``start`` and ``end``, zero-based and
        half-open. A read is left out if its whole alignment lies in one interval.

    As in csaw, secondary and supplementary alignments are never used. Reads that
    failed quality checks, and unmapped reads placed next to their mate, are used
    unless ``minq`` removes them.
    """

    pe: str = "none"
    max_frag: int = 500
    dedup: bool = False
    minq: int | None = None
    forward: bool | None = None
    restrict: Sequence[str] | None = None
    discard: pd.DataFrame | None = None
    _blacklist: dict = field(init=False, repr=False)

    def __post_init__(self):
        def put(name, value):
            object.__setattr__(self, name, value)

        if self.pe not in ("none", "both", "first", "second"):
            raise ValueError("pe must be 'none', 'both', 'first' or 'second'")
        put("max_frag", whole_number(self.max_frag, "max_frag", 1))
        if not isinstance(self.dedup, bool):
            raise ValueError("dedup must be True or False")
        if self.minq is not None:
            put("minq", whole_number(self.minq, "minq", 0))
        if self.forward is not None:
            if not isinstance(self.forward, bool):
                raise ValueError("forward must be True, False or None")
            if self.pe == "both":
                raise ValueError("forward cannot be used with pe='both'")
        if self.restrict is not None:
            names = self.restrict
            names = (names,) if isinstance(names, str) else tuple(names)
            if not names or not all(isinstance(name, str) for name in names):
                raise ValueError("restrict must name at least one chromosome")
            put("restrict", names)
        blacklist = {}
        if self.discard is not None:
            regions = _intervals(self.discard)
            put("discard", regions)
            for chrom, group in regions.groupby("chrom", sort=False, observed=True):
                order = np.argsort(group["start"].to_numpy(), kind="stable")
                start = group["start"].to_numpy()[order]
                # Of the intervals that start at or before a read, only the one that
                # reaches furthest matters. Intervals are not joined.
                reach = np.maximum.accumulate(group["end"].to_numpy()[order])
                blacklist[chrom] = start, reach
        put("_blacklist", blacklist)

    def in_blacklist(self, chrom, pos, length):
        """Whether each alignment lies completely in one blacklisted interval."""
        if chrom not in self._blacklist:
            return np.zeros(len(pos), dtype=bool)
        start, reach = self._blacklist[chrom]
        i = np.searchsorted(start, pos, side="right") - 1
        limit = np.where(i >= 0, reach[i], -1)
        return (pos < limit) & (pos + length <= limit)

    def passes(self, chrom, pos, length, fields):
        keep = ~self.in_blacklist(chrom, pos, length)
        if self.minq is not None:
            keep &= fields["mapq"] >= self.minq
        if self.dedup:
            keep &= (fields["flag"] & _DUPLICATE) == 0
        return keep


def single_reads(bam, tid, param, seen):
    """Yield start, reference length and strand of the reads that pass."""
    needed, unwanted = 0, _NOT_PRIMARY
    if param.forward is not None:
        if param.forward:
            unwanted |= _REVERSE
        else:
            needed |= _REVERSE
    if param.pe != "none":
        this, other = (_FIRST, _SECOND) if param.pe == "first" else (_SECOND, _FIRST)
        needed |= _PAIRED | this
        unwanted |= other
    for data, offsets, fields in bam.records(tid):
        flag = fields["flag"]
        seen.add(flag)
        pos = fields["pos"].astype(np.int64)
        length = bam.reference_lengths(data, offsets, fields)
        keep = param.passes(bam.names[tid], pos, length, fields)
        keep &= ((flag & needed) == needed) & ((flag & unwanted) == 0)
        yield pos[keep], length[keep], (flag[keep] & _REVERSE) != 0


class SeenReads:
    """Number of primary alignments and of those flagged as part of a pair."""

    def __init__(self):
        self.primary = self.paired = 0

    def add(self, flag):
        primary = (flag & _NOT_PRIMARY) == 0
        self.primary += int(np.count_nonzero(primary))
        self.paired += int(np.count_nonzero(primary & ((flag & _PAIRED) != 0)))


# What must be known about a read until its mate turns up.
_MATE = np.dtype(
    [
        ("pos", "i8"),
        ("length", "i8"),
        ("mate_pos", "i8"),
        ("key1", "u8"),
        ("key2", "u8"),
        ("flag", "u2"),
        ("good", "?"),
    ]
)


def _same_as_before(*keys):
    """Mark each item whose keys all equal those of the item before it."""
    same = np.ones(len(keys[0]), dtype=bool)
    same[:1] = False
    for key in keys:
        same[1:] &= key[1:] == key[:-1]
    return same


class PairedReads:
    """Collect the fragments of one chromosome while keeping few reads in memory.

    csaw looks up each read whose mate starts further left among the stored reads,
    by name, position, strand and read number. A read that has no mate yet is
    stored. A lookup removes the stored read, even if the later read is filtered
    out. Here the same is done for many reads at once. Only stored reads are kept.
    """

    def __init__(self, bam, tid, param, seen):
        self._bam, self._tid, self._param, self._seen = bam, tid, param, seen
        self.single = self.mate_unmapped = self.unoriented = 0
        self.mates_elsewhere = [], []
        self._stored = self._held = np.zeros(0, dtype=_MATE)

    def __iter__(self):
        """Yield start and length of the fragments, whatever their length."""
        for data, offsets, fields in self._bam.records(self._tid):
            self._seen.add(fields["flag"])
            reads = self._candidates(data, offsets, fields)
            if not len(reads):
                continue
            reads = np.concatenate([self._held, reads])
            # Reads with one position belong together, so wait until all are there.
            stop = np.searchsorted(reads["pos"], reads["pos"][-1])
            self._held = reads[stop:].copy()
            if stop:
                yield self._match(reads[:stop])
        yield self._match(self._held)
        self.mate_unmapped += len(self._stored)

    def _candidates(self, data, offsets, fields):
        """Count the reads without a mate on this chromosome and return the others."""
        primary = (fields["flag"] & _NOT_PRIMARY) == 0
        offsets, fields = offsets[primary], fields[primary]
        flag = fields["flag"]
        pos = fields["pos"].astype(np.int64)
        length = self._bam.reference_lengths(data, offsets, fields)
        good = self._param.passes(self._bam.names[self._tid], pos, length, fields)
        paired = (flag & _PAIRED) != 0
        self.single += int(np.count_nonzero(good & ~paired))
        lost = paired & ((flag & _MATE_UNMAPPED) != 0)
        self.mate_unmapped += int(np.count_nonzero(good & lost))
        rest = paired & ~lost
        first, second = (flag & _FIRST) != 0, (flag & _SECOND) != 0
        if np.any(rest & (first == second)):
            raise self._bam.fail(
                "a paired read is marked as both or neither of first and second"
            )
        key1, key2 = name_keys(data, offsets, fields)
        elsewhere = rest & (fields["mate_tid"] != self._tid)
        for keys, number in zip(self.mates_elsewhere, (first, second), strict=True):
            rows = elsewhere & good & number
            keys.append(np.column_stack([key1[rows], key2[rows]]))
        rest &= ~elsewhere
        reads = np.zeros(np.count_nonzero(rest), dtype=_MATE)
        columns = pos, length, fields["mate_pos"], key1, key2, flag, good
        for name, column in zip(_MATE.names, columns, strict=True):
            reads[name] = column[rest]
        return reads

    def _match(self, reads):
        looks = reads["mate_pos"] < reads["pos"]
        # If both mates start at one position, the reads of a name take turns.
        level = np.flatnonzero(reads["mate_pos"] == reads["pos"])
        if len(level):
            keys = [reads[name][level] for name in ("key2", "key1", "pos")]
            order = np.lexsort(keys)
            same = _same_as_before(*(key[order] for key in keys))
            starts = np.flatnonzero(~same)
            sizes = np.diff(np.append(starts, len(level)))
            turn = np.arange(len(level)) - np.repeat(starts, sizes)
            looks[level[order]] = turn % 2 == 1
        # A read that was filtered out is not stored, but still looks up its mate.
        used = looks | reads["good"]
        looks = np.concatenate([np.zeros(len(self._stored), dtype=bool), looks[used]])
        reads = np.concatenate([self._stored, reads[used]])
        if not len(reads):
            return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
        flag, good = reads["flag"], reads["good"]
        reverse, first = (flag & _REVERSE) != 0, (flag & _FIRST) != 0
        place = np.where(looks, reads["mate_pos"], reads["pos"]) * 4
        place += 2 * np.where(looks, (flag & _MATE_REVERSE) != 0, reverse)
        place += np.where(looks, ~first, first)
        keys = place, reads["key2"], reads["key1"]
        order = np.lexsort(keys)
        same = _same_as_before(*(key[order] for key in keys))
        # Reads are in file order within a key, so a lookup finds the read stored
        # just before it. If that was another lookup, the read is already gone.
        looking = looks[order]
        found = same.copy()
        found[1:] &= looking[1:] & ~looking[:-1]
        self.mate_unmapped += int(np.count_nonzero(looking & ~found & good[order]))
        last = np.append(~same[1:], True)
        i = np.flatnonzero(found)
        earlier, later = order[i - 1], order[i]
        usable = good[later]
        self.mate_unmapped += int(np.count_nonzero(~usable))
        earlier, later = earlier[usable], later[usable]
        left = np.where(reverse[earlier], later, earlier)
        right = np.where(reverse[earlier], earlier, later)
        start = reads["pos"][left]
        size = reads["pos"][right] + reads["length"][right] - start
        oriented = (reverse[earlier] != reverse[later]) & (size > 0)
        self.unoriented += int(np.count_nonzero(~oriented))
        self._stored = reads[np.sort(order[last & ~looking])]
        return start[oriented], size[oriented]
