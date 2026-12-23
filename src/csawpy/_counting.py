"""Count reads or fragments from BAM files in windows and regions, as csaw does.

The rules are adapted from csaw 1.46.0: windowCounts.R, regionCounts.R,
getPESizes.R, internal_resize.R and get_rle_counts.cpp (Aaron Lun). Coordinates
are zero-based and half-open. See docs/provenance.md.
"""

import os
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from numbers import Real

import numpy as np
import pandas as pd

from ._bam import BamFile
from ._intervals import _intervals
from ._labels import few, reorder
from ._reads import PairedReads, ReadParam, SeenReads, single_reads, whole_number

# The largest position in a BAM file. Far larger lengths would overflow.
_LONGEST = 2**31 - 1

BamFiles = str | os.PathLike | Sequence[str | os.PathLike] | Mapping[str, object]


@dataclass(frozen=True, eq=False)
class ReadCounts:
    """Counts with everything that later steps need.

    counts
        Windows or regions in rows, samples in columns.
    windows
        ``chrom``, ``start`` and ``end`` of each row, zero-based and half-open.
    library_sizes
        Reads or fragments of each sample that passed the filters, on all
        chromosomes used, including those outside the returned windows. Pass them
        to ``test_windows`` or ``analyze``. csaw calls them ``totals``.
    fragments
        ``ext`` is the length to which single reads were extended, or the mean
        fragment length for paired reads. ``read_length`` is the mean length of the
        single reads used. Lengths that do not apply are missing.
    chrom_sizes
        Lengths of the chromosomes used, in the order of the output.
    param, settings
        The read filters and the other arguments.
    """

    counts: pd.DataFrame
    windows: pd.DataFrame
    library_sizes: pd.Series
    fragments: pd.DataFrame
    chrom_sizes: dict[str, int]
    param: ReadParam
    settings: dict[str, object]

    def _fragment_length(self):
        """Return the length that csaw's getWidths adds to the width of each row."""
        if self.settings.get("bin"):
            return 1  # Each read or pair was counted at one base.
        if self.settings["final_ext"] is not None:
            return self.settings["final_ext"]
        lengths = self.fragments["ext"].fillna(self.fragments["read_length"])
        if lengths.isna().any():
            empty = few(list(lengths.index[lengths.isna()]))
            raise ValueError(f"the fragment length of {empty} is unknown: no reads")
        return int(lengths.mean())

    def _genome_rows(self):
        """Return how many windows these settings give without a low-count filter."""
        if "spacing" not in self.settings:
            raise ValueError(
                "counts in given regions do not show how large the genome is. Use "
                "window_counts for the background."
            )
        spacing, width = self.settings["spacing"], self.settings["width"]
        shift, sizes = self.settings["shift"], self.chrom_sizes.values()
        if self.settings["partial"]:
            return sum(-(-size // spacing) for size in sizes)
        # Windows cut short by a chromosome end were left out whatever their counts.
        first = 1 if shift else 0
        return sum(
            max((size - width + shift) // spacing - first + 1, 0) for size in sizes
        )


@dataclass(frozen=True, eq=False)
class PairSizes:
    """Fragment lengths, sorted, and numbers of reads and pairs.

    ``diagnostics`` has csaw's entries. ``total_reads`` counts reads, including
    those on unused chromosomes. ``mapped_reads`` counts reads that passed the
    filters. ``single`` reads are not part of a pair. ``mate_unmapped``,
    ``unoriented`` and ``inter_chr`` count pairs that lost one read, have reads that
    do not face each other, or have reads on two chromosomes.
    """

    sizes: np.ndarray
    diagnostics: pd.Series


class _Windows:
    """Count overlaps with evenly spaced windows on one chromosome."""

    def __init__(self, size, width, spacing, shift):
        self.size, self.width, self.spacing = size, width, spacing
        # The first window is dropped if the shift moves it off the chromosome.
        self.origin = -shift if shift < width else spacing - shift
        self.n = max(-(-(size - self.origin) // spacing), 0)

    def tally(self):
        return np.zeros(self.n + 1, dtype=np.int32)

    def add(self, tally, start, end):
        first = (start - self.width - self.origin) // self.spacing + 1
        stop = (end - 1 - self.origin) // self.spacing + 1
        _add(tally, np.clip(first, 0, self.n), 1)
        _add(tally, np.clip(stop, 0, self.n), -1)

    def counts(self, tally):
        return np.cumsum(tally[: self.n], dtype=np.int32)

    def bounds(self, rows):
        start = rows * self.spacing + self.origin
        return start, start + self.width


class _Regions:
    """Count overlaps with any intervals on one chromosome."""

    def __init__(self, start, end):
        self.n = len(start)
        self.starts, self.ends = np.sort(start), np.sort(end)
        self.start_rank = np.searchsorted(self.starts, start)
        self.end_rank = np.searchsorted(self.ends, end)

    def tally(self):
        return np.zeros((2, self.n + 1), dtype=np.int64)

    def add(self, tally, start, end):
        _add(tally[0], np.searchsorted(self.ends, start, side="right"), 1)
        _add(tally[1], np.searchsorted(self.starts, end, side="left"), 1)

    def counts(self, tally):
        # Fragments that start before a region ends, less those that end before it.
        begun, over = np.cumsum(tally, axis=1)
        return begun[self.end_rank] - over[self.start_rank]


def _add(target, index, sign):
    # Reads are sorted, so only a small part of the target changes.
    if len(index):
        low = index.min()
        change = sign * np.bincount(index - low)
        target[low : low + len(change)] += change.astype(target.dtype)


def _resize(start, end, final, size):
    """Resize around the middle if asked, then cut at the chromosome ends."""
    if final is not None:
        extra = end - start - final
        start = start + extra // 2
        end = end + -extra // 2
    return np.clip(start, 0, size - 1), np.clip(end, 1, size)


class _Library:
    def __init__(self, name, bam, ext):
        self.name, self.bam, self.ext = name, bam, ext
        self.tids = {chrom: i for i, chrom in enumerate(bam.names)}
        self.total = self.bases = 0
        self.seen = SeenReads()

    def fragments(self, chrom, size, param, final, middle):
        """Yield start and end of the fragments on one chromosome."""
        tid = self.tids[chrom]
        if param.pe == "both":
            for start, length in PairedReads(self.bam, tid, param, self.seen):
                keep = length <= param.max_frag
                start, length = start[keep], length[keep]
                self._note(length)
                if middle:
                    start = np.minimum(start + length // 2, size - 1)
                    yield start, start + 1
                else:
                    yield _resize(start, start + length, final, size)
            return
        for start, length, reverse in single_reads(self.bam, tid, param, self.seen):
            self._note(length)
            end = start + length
            if self.ext is not None:
                start = np.where(reverse, end - self.ext, start)
                end = start + self.ext
            yield _resize(start, end, final, size)

    def _note(self, length):
        self.total += len(length)
        self.bases += int(length.sum())

    def mean(self):
        return round(self.bases / self.total) if self.total else pd.NA


def _length(value, name, least=1):
    return whole_number(value, name, least, _LONGEST)


def _open(bam_files):
    if isinstance(bam_files, (str, os.PathLike)):
        bam_files = [bam_files]
    if isinstance(bam_files, pd.Series):
        if not bam_files.index.is_unique:
            raise ValueError("bam_files has duplicate sample names")
        bam_files = bam_files.to_dict()
    if isinstance(bam_files, Mapping):
        files = dict(bam_files)
    else:
        paths = list(bam_files)
        files = {os.path.basename(os.fspath(path)): path for path in paths}
        if len(files) != len(paths):
            raise ValueError(
                "bam_files have the same file name more than once. "
                "Pass a mapping from sample names to paths."
            )
    if not files:
        raise ValueError("at least one BAM file is required")
    return {name: BamFile(path) for name, path in files.items()}


def _chromosomes(bams, param):
    """Return the chromosomes to use with their lengths, in the first file's order."""
    sizes = {
        name: dict(zip(bam.names, bam.sizes, strict=True)) for name, bam in bams.items()
    }
    (first, chosen), *others = sizes.items()
    if param.restrict is not None:
        for name, known in sizes.items():
            absent = [chrom for chrom in param.restrict if chrom not in known]
            if absent:
                raise ValueError(
                    f"{name!r} has no chromosome {few(absent)} given in restrict. "
                    f"It has {few(list(known))}."
                )
        chosen = {c: size for c, size in chosen.items() if c in param.restrict}
    shared = {
        chrom: size
        for chrom, size in chosen.items()
        if all(chrom in known for _, known in others)
    }
    if not shared:
        raise ValueError("the BAM files have no chromosome name in common")
    if param.restrict is None and any(set(k) != set(shared) for k in sizes.values()):
        warnings.warn(
            f"the BAM files list different chromosomes. Only the {len(shared)} "
            "that are in every file are used.",
            stacklevel=3,
        )
    for name, known in others:
        for chrom, size in shared.items():
            if known[chrom] != size:
                raise ValueError(
                    f"chromosome {chrom!r} has {size} bases in {first!r} but "
                    f"{known[chrom]} in {name!r}. Were they aligned to the same genome?"
                )
    if param.discard is not None and len(param.discard):
        _require_overlap(param.discard["chrom"], sizes[first], "discard")
    return shared


def _require_overlap(chrom, known, label):
    names = list(dict.fromkeys(chrom))
    if not any(name in known for name in names):
        raise ValueError(
            f"{label} shares no chromosome name with the BAM files: it has "
            f"{few(names)}, the BAM files have {few(list(known))}"
        )
    return names


def _libraries(bam_files, ext, param):
    if not isinstance(param, ReadParam):
        raise TypeError("param must be a ReadParam")
    bams = _open(bam_files)
    if ext is None or isinstance(ext, Real):
        lengths = [ext] * len(bams)
    else:
        if isinstance(ext, Mapping):
            ext = pd.Series(dict(ext), dtype=object)
        if isinstance(ext, pd.Series):
            ext = reorder(ext, pd.Index(bams), "ext", "bam_files", "sample names")
        lengths = [None if pd.isna(value) else value for value in ext]
        if len(lengths) != len(bams):
            raise ValueError("ext must have one length for each BAM file")
    lengths = [None if e is None else _length(e, "ext") for e in lengths]
    libraries = [
        _Library(name, bam, e)
        for (name, bam), e in zip(bams.items(), lengths, strict=True)
    ]
    return libraries, _chromosomes(bams, param)


def _count(library, target, chrom, size, param, final, middle=False):
    tally = target.tally()
    for start, end in library.fragments(chrom, size, param, final, middle):
        target.add(tally, start, end)
    return target.counts(tally)


def _require_pairs(name, seen, param):
    if param.pe != "none" and seen.primary and not seen.paired:
        raise ValueError(f"{name!r} has no paired reads. Use pe='none'.")


def _result(libraries, counts, windows, sizes, param, settings):
    names = pd.Index([library.name for library in libraries])
    for library in libraries:
        _require_pairs(library.name, library.seen, param)
    means = [library.mean() for library in libraries]
    unknown = [pd.NA] * len(libraries)
    if param.pe == "both":
        ext, read_length = means, unknown
    else:
        ext = [pd.NA if lib.ext is None else lib.ext for lib in libraries]
        read_length = means
    fragments = pd.DataFrame(
        {"ext": ext, "read_length": read_length}, index=names, dtype="Int64"
    )
    return ReadCounts(
        counts=pd.DataFrame(counts, index=windows.index, columns=names),
        windows=windows,
        library_sizes=pd.Series(
            [library.total for library in libraries],
            index=names,
            name="library_size",
            dtype=np.int64,
        ),
        fragments=fragments,
        chrom_sizes=sizes,
        param=param,
        settings=settings,
    )


def window_counts(
    bam_files: BamFiles,
    spacing: int = 50,
    width: int | None = None,
    ext: int | Sequence[int | None] | Mapping[str, int | None] | None = 100,
    shift: int = 0,
    filter: float = 10,
    bin: bool = False,
    param: ReadParam | None = None,
    *,
    final_ext: int | None = None,
    partial: bool = False,
) -> ReadCounts:
    """Count reads or fragments in sliding windows, like csaw's windowCounts.

    ``bam_files`` is a path, a list of paths or a mapping from sample names to
    paths. The files must be sorted by coordinate and indexed. Chromosomes are
    returned in the order of the first file's header.

    Windows of ``width`` bases (default: ``spacing``) start every ``spacing`` bases,
    moved left by ``shift``. A fragment counts once in every window it overlaps.
    Windows with a smaller sum over all samples than ``filter`` are left out.

    ``ext`` is the length to which single reads are extended in their direction. It
    may differ between samples. None uses the reads as they are. ``final_ext`` then
    resizes all fragments around their middle, as the second element of csaw's
    list does. With ``bin=True``, windows of ``width`` bases lie side by side, each
    read counts once by its 5' end and each pair by its middle. This ignores
    ``spacing``, ``ext`` and ``final_ext``, and ``filter`` is at most 1.

    Windows that a chromosome end would cut short are left out. ``partial=True``
    keeps them, cut to the chromosome, as csaw does. Library sizes are the same
    either way. ``param`` chooses the reads, see ``ReadParam``.
    """
    param = ReadParam() if param is None else param
    spacing = _length(spacing, "spacing")
    width = spacing if width is None else _length(width, "width")
    shift = _length(shift, "shift", 0)
    final_ext = None if final_ext is None else _length(final_ext, "final_ext")
    if isinstance(filter, bool) or not isinstance(filter, Real) or np.isnan(filter):
        raise ValueError("filter must be a number")
    if not isinstance(bin, bool) or not isinstance(partial, bool):
        raise ValueError("bin and partial must be True or False")
    if bin:
        spacing, ext, final_ext, filter = width, 1, None, min(1, filter)
    if shift >= spacing:
        raise ValueError("shift must be less than the spacing")
    libraries, sizes = _libraries(bam_files, ext, param)
    counts, chroms, starts, ends = [], [], [], []
    for chrom, size in sizes.items():
        target = _Windows(size, width, spacing, shift)
        found = np.zeros((target.n, len(libraries)), dtype=np.int32, order="F")
        for j, library in enumerate(libraries):
            found[:, j] = _count(library, target, chrom, size, param, final_ext, bin)
        rows = np.flatnonzero(found.sum(axis=1) >= filter)
        start, end = target.bounds(rows)
        if not partial:
            whole = (start >= 0) & (end <= size)
            rows, start, end = rows[whole], start[whole], end[whole]
        counts.append(found[rows].astype(np.int64))
        chroms += [chrom] * len(rows)
        starts.append(np.maximum(start, 0))
        ends.append(np.minimum(end, size))
    windows = pd.DataFrame(
        {"chrom": chroms, "start": np.concatenate(starts), "end": np.concatenate(ends)}
    )
    settings = {
        "spacing": spacing,
        "width": width,
        "shift": shift,
        "filter": filter,
        "bin": bin,
        "final_ext": final_ext,
        "partial": partial,
    }
    return _result(libraries, np.vstack(counts), windows, sizes, param, settings)


def region_counts(
    bam_files: BamFiles,
    regions: pd.DataFrame,
    ext: int | Sequence[int | None] | Mapping[str, int | None] | None = 100,
    param: ReadParam | None = None,
    *,
    final_ext: int | None = None,
) -> ReadCounts:
    """Count reads or fragments in given regions, like csaw's regionCounts.

    ``regions`` has ``chrom``, ``start`` and ``end``, zero-based and half-open. The
    result has its rows and index. A fragment counts once in every region it
    overlaps. The other arguments are those of ``window_counts``. Library sizes
    include all chromosomes used, not only those with regions.

    Regions that share no chromosome name with the BAM files raise an error. Regions
    on chromosomes that are not counted, for example because of ``restrict``, get
    zeros as in csaw, with a warning.
    """
    param = ReadParam() if param is None else param
    final_ext = None if final_ext is None else _length(final_ext, "final_ext")
    windows = _intervals(regions)
    libraries, sizes = _libraries(bam_files, ext, param)
    if len(windows):
        known = dict.fromkeys(name for lib in libraries for name in lib.bam.names)
        names = _require_overlap(windows["chrom"], known, "regions")
        absent = [name for name in names if name not in sizes]
        if absent:
            warnings.warn(
                f"regions on {few(absent)} get zero counts, because these "
                "chromosomes are not counted",
                stacklevel=2,
            )
    counts = np.zeros((len(windows), len(libraries)), dtype=np.int64)
    rows_of = windows.groupby("chrom", sort=False, observed=True).indices
    for chrom, size in sizes.items():
        rows = rows_of.get(chrom, np.zeros(0, dtype=np.intp))
        target = _Regions(
            windows["start"].to_numpy()[rows], windows["end"].to_numpy()[rows]
        )
        # Chromosomes without regions are read too, for the library sizes.
        for j, library in enumerate(libraries):
            counts[rows, j] = _count(library, target, chrom, size, param, final_ext)
    return _result(libraries, counts, windows, sizes, param, {"final_ext": final_ext})


def get_pe_sizes(
    bam_file: str | os.PathLike, param: ReadParam | None = None
) -> PairSizes:
    """Return fragment lengths and pairing numbers, like csaw's getPESizes.

    Use this to choose ``max_frag``, which is ignored here. The default ``param`` is
    ``ReadParam(pe="both")``. The lengths are sorted, because their order in csaw
    has no meaning.
    """
    param = ReadParam(pe="both") if param is None else param
    if not isinstance(param, ReadParam) or param.pe != "both":
        raise ValueError("param must be a ReadParam with pe='both'")
    bam = BamFile(bam_file)
    sizes = _chromosomes({bam.path.name: bam}, param)
    tids = [i for i, name in enumerate(bam.names) if name in sizes]
    seen, lengths = SeenReads(), []
    single = lost = unoriented = 0
    elsewhere = [], []
    for tid in tids:
        pairs = PairedReads(bam, tid, param, seen)
        for start, length in pairs:
            lengths.append(np.minimum(start + length, bam.sizes[tid]) - start)
        single += pairs.single
        lost += pairs.mate_unmapped
        unoriented += pairs.unoriented
        for keys, new in zip(elsewhere, pairs.mates_elsewhere, strict=True):
            keys += new
    _require_pairs(bam.path.name, seen, param)
    first, second = (_name_index(keys) for keys in elsewhere)
    two_chromosomes = int(first.isin(second).sum())
    # The other mate was filtered out or is on an unused chromosome.
    lost += len(first) + len(second) - 2 * two_chromosomes
    lengths = np.sort(np.concatenate(lengths))
    diagnostics = {
        "total_reads": seen.primary + bam.count_other_records(tids),
        "mapped_reads": single
        + lost
        + 2 * (unoriented + two_chromosomes + len(lengths)),
        "single": single,
        "mate_unmapped": lost,
        "unoriented": unoriented,
        "inter_chr": two_chromosomes,
    }
    return PairSizes(lengths, pd.Series(diagnostics, dtype=np.int64))


def _name_index(keys):
    keys = np.concatenate([np.zeros((0, 2), dtype=np.uint64), *keys])
    return pd.MultiIndex.from_arrays([keys[:, 0], keys[:, 1]])
