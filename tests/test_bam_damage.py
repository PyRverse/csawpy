"""Damaged, incomplete or malformed files must raise an error, not lose reads."""

import random
import shutil
import struct
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from bam_writer import (
    END_MARKER,
    block,
    compress,
    header,
    index_bytes,
    record,
    sort_key,
    write_bam,
)

import csawpy as cs
from csawpy import _bam

ROOT = Path(__file__).parents[1] / "reference" / "bam"
CHROMS = {"chr1": 5000, "chr2": 3000, "chr3": 400}
ONE = {"chr1": 5000}


def reads(n=60, seed=1):
    rng = random.Random(seed)
    out = [record("lost", 4, -1, -1, 0, "")]
    for i in range(n):
        tid, pos, size = rng.choice((0, 0, 1)), rng.randrange(2000), rng.randint(1, 300)
        ends = (pos, 99, pos + size), (pos + size, 147, pos)
        for start, flag, mate in ends:
            name = f"r{i}"
            out.append(record(name, flag, tid, start, 30, "9S20M", tid, mate))
    return sorted(out, key=sort_key)


def outcome(path, **options):
    """Return every result as plain numbers."""
    pairs = cs.ReadParam(pe="both", **options)
    counts = cs.window_counts(path, filter=1, param=cs.ReadParam(**options))
    sizes = cs.get_pe_sizes(path, pairs)
    return (
        counts.windows.to_numpy().tolist(),
        counts.counts.to_numpy().tolist(),
        counts.library_sizes.tolist(),
        sizes.sizes.tolist(),
        sizes.diagnostics.tolist(),
    )


def blocks(data):
    """Return the start of each block and the end of the file."""
    starts = [0]
    while starts[-1] < len(data):
        size = struct.unpack_from("<H", data, starts[-1] + 16)[0] + 1
        starts.append(starts[-1] + size)
    return starts


def write_blocks(path, *parts):
    """Write a file with one block per part and return where each block starts."""
    packed = [block(part) for part in parts]
    path.write_bytes(b"".join(packed) + END_MARKER)
    return np.cumsum([0, *map(len, packed)]).tolist()


def write_index(path, *span, unplaced=0, metadata=True):
    """Write an index for a file with one chromosome."""
    encoded = index_bytes(ONE, [span], unplaced, metadata=metadata)
    Path(f"{path}.bai").write_bytes(encoded)


@pytest.fixture
def bam(tmp_path):
    return write_bam(tmp_path / "x.bam", CHROMS, reads(), block_size=500)


def test_file_cut_anywhere(bam):
    data = bam.read_bytes()
    edges = blocks(data)
    assert len(edges) > 10
    for stop in {*edges[:-1], *(edge + 5 for edge in edges[:-1]), len(data) - 1}:
        bam.write_bytes(data[:stop])
        with pytest.raises(cs.BamError):
            outcome(bam)


def test_file_cut_at_a_block_and_closed_again(bam):
    """The end marker alone does not prove that a file is complete."""
    data = bam.read_bytes()
    # The last block before the marker has only the read without a position, which
    # is not used, so begin with the block before it.
    whole = outcome(bam)
    for stop in blocks(data)[:-2]:
        bam.write_bytes(data[:stop] + END_MARKER)
        try:
            found = outcome(bam)
        except cs.BamError:
            continue
        assert found == whole


def test_missing_end_marker(bam):
    bam.write_bytes(bam.read_bytes()[: -len(END_MARKER)])
    with pytest.raises(cs.BamError, match="end-of-file marker is missing"):
        cs.window_counts(bam)


def test_empty_blocks_are_allowed(tmp_path):
    records = reads()
    path = write_bam(tmp_path / "x.bam", CHROMS, records, block_size=500)
    expected = outcome(path)
    head = header(CHROMS)
    # Programs that join BAM files leave empty blocks between the parts.
    data = block(head) + END_MARKER
    spans = [[None, None, 0, 0] for _ in CHROMS]
    for item in records:
        tid = struct.unpack_from("<i", item, 4)[0]
        start = len(data) << 16
        data += block(item) + END_MARKER
        if tid >= 0:
            spans[tid][0] = start if spans[tid][0] is None else spans[tid][0]
            spans[tid][1] = len(data) << 16
            spans[tid][2] += 1
    path.write_bytes(data + END_MARKER)
    spans = [None if span[0] is None else tuple(span) for span in spans]
    Path(f"{path}.bai").write_bytes(index_bytes(CHROMS, spans, 1))
    assert outcome(path) == expected


@pytest.mark.parametrize("extra", [-1, 0, 1])
def test_header_that_fills_a_block(tmp_path, extra):
    """Offsets in a block have 16 bits, so its end is the start of the next block."""
    expected = outcome(write_bam(tmp_path / "x.bam", CHROMS, reads()))
    text = "@CO\t" + "x" * (65536 + extra - len(header(CHROMS, "")) - 4)
    assert len(header(CHROMS, text)) == 65536 + extra
    path = write_bam(tmp_path / "x.bam", CHROMS, reads(), 65536, text=text)
    assert outcome(path) == expected


@pytest.mark.parametrize("kind", ["bai", "csi"])
@pytest.mark.parametrize("metadata", [True, False])
def test_index_kinds(tmp_path, kind, metadata):
    expected = outcome(write_bam(tmp_path / "x.bam", CHROMS, reads(), 500))
    path = tmp_path / "y.bam"
    write_bam(path, CHROMS, reads(), 500, index=kind, metadata=metadata)
    assert outcome(path) == expected
    # Some programs replace the file ending.
    Path(f"{path}.{kind}").rename(path.with_suffix(f".{kind}"))
    assert outcome(path) == expected


def test_missing_or_wrong_index(tmp_path):
    path = write_bam(tmp_path / "x.bam", CHROMS, reads(), 500)
    index = Path(f"{path}.bai")
    good = index.read_bytes()
    index.unlink()
    with pytest.raises(FileNotFoundError, match="no .bai or .csi index"):
        cs.window_counts(path)
    for n, seed, chroms in ((60, 2, CHROMS), (61, 1, CHROMS), (60, 1, {"chr1": 5000})):
        records = reads(n, seed)
        if len(chroms) == 1:
            records = [r for r in records if struct.unpack_from("<i", r, 4)[0] <= 0]
        other = write_bam(tmp_path / "other.bam", chroms, records, 500)
        index.write_bytes(Path(f"{other}.bai").read_bytes())
        with pytest.raises(cs.BamError, match="does not fit"):
            cs.window_counts(path)
    for bad in (b"", good[:-9], good[:40], b"BAM\x01" + good[4:], good + b"\0"):
        index.write_bytes(bad)
        with pytest.raises(cs.BamError, match="index"):
            cs.window_counts(path)


@pytest.mark.parametrize("metadata", [True, False])
@pytest.mark.parametrize("chrom", CHROMS)
def test_index_that_leaves_out_reads(tmp_path, metadata, chrom):
    """Reads that an index does not list must not be lost, for any chromosome used."""
    records = reads()
    path = write_bam(tmp_path / "x.bam", CHROMS, records, 500, metadata=metadata)
    full = path.read_bytes()
    tids = [struct.unpack_from("<i", item, 4)[0] for item in records]
    for tid in (0, 1):
        for drop in (slice(0, 2), slice(-2, None), slice(None)):
            unwanted = [i for i, t in enumerate(tids) if t == tid][drop]
            head = header(CHROMS)
            _, offset = compress(head + b"".join(records), 500)
            edges = np.cumsum([len(head), *map(len, records)]).tolist()
            spans = []
            for t in range(3):
                own = [i for i, u in enumerate(tids) if u == t and i not in unwanted]
                first, last = (own[0], own[-1]) if own else (0, 0)
                span = (offset(edges[first]), offset(edges[last + 1]), len(own), 0)
                spans.append(span if own else None)
            encoded = index_bytes(CHROMS, spans, 1, metadata=metadata)
            Path(f"{path}.bai").write_bytes(encoded)
            assert path.read_bytes() == full
            param = cs.ReadParam(restrict=chrom)
            if CHROMS[chrom] == CHROMS[list(CHROMS)[tid]]:
                with pytest.raises(cs.BamError, match="does not fit"):
                    cs.window_counts(path, param=param)
            with pytest.raises(cs.BamError, match="does not fit"):
                cs.window_counts(path)


def test_wrong_number_of_reads(tmp_path):
    path = write_bam(tmp_path / "x.bam", CHROMS, reads(), 500)
    index = Path(f"{path}.bai")
    data = bytearray(index.read_bytes())
    # Header, bins, one data bin with one chunk, then the metadata bin.
    at = 8 + 4 + 8 + 16 + 8 + 16
    data[at] += 1
    index.write_bytes(bytes(data))
    with pytest.raises(cs.BamError, match="lists"):
        cs.window_counts(path)


def test_unsorted(tmp_path):
    records = reads()
    records[3], records[9] = records[9], records[3]
    path = write_bam(tmp_path / "x.bam", CHROMS, records, 500)
    with pytest.raises(cs.BamError, match="not sorted"):
        cs.window_counts(path)
    by_name = [record(f"r{i}", 0, i % 2, i, 30, "9M") for i in range(20)]
    path = write_bam(tmp_path / "x.bam", CHROMS, by_name, 500)
    with pytest.raises(cs.BamError):
        cs.window_counts(path)


def test_unsorted_between_pieces(tmp_path, monkeypatch):
    """Each piece is sorted, but the second one belongs before the first."""
    parts = []
    for start in (500, 100):
        ends = (99, start, start + 40), (147, start + 40, start)
        parts.append(
            b"".join(
                record(f"{start}-{i}", flag, 0, pos, 30, "20M", 0, mate)
                for flag, pos, mate in ends
                for i in range(10)
            )
        )
    path = tmp_path / "x.bam"
    starts = write_blocks(path, header(ONE), *parts)
    write_index(path, starts[1] << 16, starts[3] << 16, 40, 0)
    monkeypatch.setattr(_bam, "_PIECE", 1)
    for count in (cs.get_pe_sizes, cs.window_counts):
        with pytest.raises(cs.BamError, match="not sorted"):
            count(path)


def test_wrong_number_of_unplaced_reads(bam):
    index = Path(f"{bam}.bai")
    data = bytearray(index.read_bytes())
    data[-8] += 5
    index.write_bytes(bytes(data))
    with pytest.raises(cs.BamError, match="lists 6 reads without a position"):
        cs.get_pe_sizes(bam)


def test_index_that_contradicts_itself(bam):
    index = Path(f"{bam}.bai")
    data = bytearray(index.read_bytes())
    # The end of the first chromosome, in the metadata bin.
    struct.pack_into("<Q", data, 52, struct.unpack_from("<Q", data, 52)[0] - 1)
    index.write_bytes(bytes(data))
    with pytest.raises(cs.BamError, match="positions disagree"):
        cs.window_counts(bam)


def test_index_that_ends_inside_a_record(tmp_path):
    """The rest of the last read looks like a read without a position."""
    path = tmp_path / "x.bam"
    data = b"".join(record(f"r{i}", 0, 0, i, 30, "20M") for i in range(5))
    starts = write_blocks(path, header(ONE), data)
    stop = starts[1] << 16 | len(data) - 10
    write_index(path, starts[1] << 16, stop, metadata=False)
    with pytest.raises(cs.BamError, match="ends inside a record"):
        cs.window_counts(path)


def test_reads_after_the_last_chromosome(tmp_path):
    path = tmp_path / "x.bam"
    placed = record("a", 1 | 8 | 64, 0, 5, 30, "20M")
    unplaced = record("b", 4, -1, -1, 0, "")
    for data, reason in (
        (unplaced + unplaced[:-1], "ends inside a record"),
        (unplaced + placed, "not sorted"),
    ):
        starts = write_blocks(path, header(ONE), placed, data)
        write_index(path, starts[1] << 16, starts[2] << 16, metadata=False)
        with pytest.raises(cs.BamError, match=reason):
            cs.get_pe_sizes(path)


def test_stop_inside_a_block(bam):
    """Reading up to a place that is not the start of a block must not run past it."""
    starts = blocks(bam.read_bytes())
    file = _bam.BamFile(bam)
    with open(bam, "rb") as handle:
        pieces = file._pieces(handle, starts[1] << 16, starts[3] - 5 << 16 | 1)
        with pytest.raises(cs.BamError, match="no block at a stated position"):
            list(pieces)


def test_large_chromosomes_are_read_in_pieces(tmp_path):
    """This uses the real limit, which bounds the memory for deep files."""
    path = tmp_path / "x.bam"
    records = [record(f"r{i}", 0, 0, i, 30, "300000M") for i in range(30)]
    write_bam(path, {"chr1": 400000}, records)
    pieces = [(len(data), len(at)) for data, at, _ in _bam.BamFile(path).records(0)]
    sizes, counts = zip(*pieces, strict=True)
    assert sum(counts) == 30
    assert sum(sizes) > 13_000_000
    assert max(sizes) < 5_000_000


def test_other_formats(tmp_path):
    path = tmp_path / "x.bam"
    Path(f"{path}.bai").write_bytes(b"")
    for data, reason in (
        (b"", "not a BAM"),
        (b"CRAM" + bytes(30), "CRAM is not supported"),
        (b"@HD\tVN:1.6\n", "not a BAM"),
        (block(b"@HD\tVN:1.6\n") + END_MARKER, "not a BAM"),
        (b"\x1f\x8b\x08\0" + bytes(40), "no BGZF block"),
    ):
        path.write_bytes(data)
        with pytest.raises(cs.BamError, match=reason):
            cs.window_counts(path)


def malformed(offset, value, form="<i"):
    data = bytearray(record("name", 0, 0, 5, 30, "20M"))
    struct.pack_into(form, data, offset, value)
    return bytes(data)


@pytest.mark.parametrize(
    "bad",
    [
        malformed(0, 0),
        malformed(0, -1),
        malformed(0, -4),
        malformed(0, -(2**31)),
        malformed(0, 31),
        malformed(0, 2**31 - 1),
        malformed(0, 60),
        malformed(4, 7),
        malformed(8, -1),
        malformed(8, 5000),
        malformed(12, 0, "<B"),
        malformed(12, 250, "<B"),
        malformed(12, 4, "<B"),
        malformed(16, 65535, "<H"),
        malformed(20, -1),
        malformed(20, 2**31 - 1),
        malformed(24, 3),
        malformed(24, -2),
        malformed(28, -2),
        malformed(41, 20 << 4 | 9, "<I"),
    ],
)
def test_malformed_record(tmp_path, bad):
    good = [record(f"r{i}", 0, 0, 5 + i, 30, "20M") for i in range(40)]
    for records in ([bad, *good], [*good[:1], bad, *good[1:]], [*good, bad]):
        path = tmp_path / "x.bam"
        head = header(CHROMS)
        data = head + b"".join(records)
        packed, offset = compress(data, 200)
        path.write_bytes(packed)
        spans = [(offset(len(head)), offset(len(data)), len(records), 0), None, None]
        Path(f"{path}.bai").write_bytes(index_bytes(CHROMS, spans, 0))
        with pytest.raises(cs.BamError):
            cs.window_counts(path)


@pytest.mark.parametrize(
    "chroms, change",
    [
        ({"chr1": 10, "chr2": 10}, lambda data: data.replace(b"chr2", b"chr1")),
        ({"chr1": -5}, None),
        ({"": 10}, None),
        ({"a\0b": 10}, None),
        ({"chr1": 10}, lambda data: data.replace(b"chr1", b"chr\xff")),
        ({"chr1": 10}, lambda data: data[:4] + struct.pack("<i", -1) + data[8:]),
        ({"chr1": 10}, lambda data: data[:4] + struct.pack("<i", 2**30) + data[8:]),
        ({"chr1": 10}, lambda data: data[:4] + struct.pack("<i", 99) + data[8:]),
        ({"chr1": 10}, lambda data: data[:-17] + struct.pack("<i", -1) + data[-13:]),
        ({"chr1": 10}, lambda data: data[:-17] + struct.pack("<i", 99) + data[-13:]),
    ],
)
def test_malformed_header(tmp_path, chroms, change):
    data = header(chroms)
    path = tmp_path / "x.bam"
    path.write_bytes(compress(change(data) if change else data, 500)[0])
    index = index_bytes(chroms, [None] * len(chroms), 0)
    Path(f"{path}.bai").write_bytes(index)
    with pytest.raises(cs.BamError):
        cs.window_counts(path)


def test_read_that_is_neither_first_nor_second(tmp_path):
    for flag in (1, 1 | 64 | 128):
        records = [record("r", flag, 0, 5, 30, "20M", 0, 9)]
        path = write_bam(tmp_path / "x.bam", CHROMS, records)
        with pytest.raises(cs.BamError, match="both or neither"):
            cs.get_pe_sizes(path)


@pytest.mark.parametrize("name", ["paired-a.bam", "paired-a.bam.bai"])
def test_changed_bytes(tmp_path, name):
    """A changed byte gives an error or, where it has no meaning, the same result."""
    path = tmp_path / "paired-a.bam"
    for file in (path.name, f"{path.name}.bai"):
        shutil.copy(ROOT / file, tmp_path / file)
    expected = outcome(path)
    target = tmp_path / name
    data = target.read_bytes()
    rng, errors = random.Random(7), 0
    for _ in range(60):
        changed = bytearray(data)
        changed[rng.randrange(len(data))] ^= 1 << rng.randrange(8)
        target.write_bytes(bytes(changed))
        try:
            found = outcome(path)
        except cs.BamError:
            errors += 1
        else:
            assert found == expected
    assert errors > 10


def test_changed_records(tmp_path, monkeypatch):
    """Valid checksums around wrong records: any result or error, but no other fault.

    Blocks are stored without compression, so the index stays right.
    """
    path = tmp_path / "x.bam"
    records = reads()
    write_bam(path, CHROMS, records, 500, level=0)
    data = header(CHROMS) + b"".join(records)
    packed = path.read_bytes()
    assert compress(data, 500, 0)[0] == packed
    rng, errors = random.Random(8), 0
    for _ in range(150):
        changed = bytearray(data)
        for _ in range(rng.choice((1, 1, 4))):
            changed[rng.randrange(len(data))] = rng.randrange(256)
        path.write_bytes(compress(bytes(changed), 500, 0)[0])
        try:
            outcome(path)
        except cs.BamError:
            errors += 1
        except ValueError as error:
            # A changed header may leave no paired read or no known chromosome.
            assert "no paired reads" in str(error)
    assert errors > 30


def test_large_blocks_are_rejected(tmp_path):
    """A block that inflates to more than 64 kB is malformed and is not unpacked."""
    path = write_bam(tmp_path / "x.bam", CHROMS, reads(), 500)
    data = block(header(CHROMS) + bytes(10_000_000)) + END_MARKER
    path.write_bytes(data)
    with pytest.raises(cs.BamError, match="damaged"):
        cs.window_counts(path)


def test_reads_wait_for_their_mate(tmp_path, monkeypatch):
    """Only reads without a mate so far are kept, whatever the depth."""
    from csawpy import _reads

    kept = []
    match = _reads.PairedReads._match

    def watch(self, new):
        out = match(self, new)
        kept.append(len(self._stored) + len(self._held))
        return out

    monkeypatch.setattr(_reads.PairedReads, "_match", watch)
    monkeypatch.setattr(_bam, "_PIECE", 1)
    records = []
    for i in range(1500):
        records.append(record(f"r{i}", 99, 0, 3 * i, 30, "20M", 0, 3 * i + 30))
        records.append(record(f"r{i}", 147, 0, 3 * i + 30, 30, "20M", 0, 3 * i))
    records.sort(key=sort_key)
    path = write_bam(tmp_path / "x.bam", CHROMS, records, 500)
    assert cs.get_pe_sizes(path).sizes.tolist() == [50] * 1500
    assert max(kept) < 30


def test_no_warnings_from_numpy(tmp_path):
    path = write_bam(tmp_path / "x.bam", CHROMS, [])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = cs.window_counts(path)
        assert cs.get_pe_sizes(path).diagnostics.eq(0).all()
    assert result.library_sizes.tolist() == [0]
    assert len(result.windows) == len(result.counts) == 0
    assert result.fragments["read_length"].isna().all()
    assert isinstance(result.windows, pd.DataFrame)
