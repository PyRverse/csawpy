"""Read coordinate-sorted, indexed BAM files with zlib and NumPy only.

The layout follows the SAM/BAM specification (SAMv1, sections 4 and 5.2) and the
CSI index description. Nothing is copied from htslib.

Reading stops with an error if anything does not fit together. Every block is
checked against its checksum. A chromosome is read from the end of the one before
it to the start of the next one, and the number of records is compared with the
index, so missing reads cannot pass as low coverage.
"""

import os
import struct
import zlib
from pathlib import Path

import numpy as np

# The fixed part of an alignment record, including its leading block size.
RECORD = np.dtype(
    [
        ("size", "<i4"),
        ("tid", "<i4"),
        ("pos", "<i4"),
        ("l_name", "u1"),
        ("mapq", "u1"),
        ("bin", "<u2"),
        ("n_cigar", "<u2"),
        ("flag", "<u2"),
        ("l_seq", "<i4"),
        ("mate_tid", "<i4"),
        ("mate_pos", "<i4"),
        ("tlen", "<i4"),
    ]
)
_FIXED = RECORD.itemsize
_INT = struct.Struct("<i")
_BIN = struct.Struct("<Ii")
_CSI_BIN = struct.Struct("<IQi")
_SPAN = struct.Struct("<4Q")
_BLOCK_START = b"\x1f\x8b\x08\x04"
_END_MARKER = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
_MAX_BLOCK = 1 << 16
# Longer than any real record. A larger value means that the file is malformed.
_MAX_RECORD = 1 << 28
_MAX_HEADER = 1 << 29
# Bytes inflated before the records in them are used. This sets the memory need.
_PIECE = 1 << 22
# The CIGAR operations M, D, N, = and X cover reference bases.
_ON_REFERENCE = np.isin(np.arange(16), [0, 2, 3, 7, 8])
_LAST_OPERATION = 8


class BamError(ValueError):
    """A BAM file or its index is damaged, incomplete, unsorted or mismatched."""


def _inflate(raw, size, checksum):
    # max_length stops a malformed block from filling the memory.
    engine = zlib.decompressobj(-15)
    out = engine.decompress(raw, _MAX_BLOCK + 1)
    if not engine.eof or engine.unused_data or len(out) != size:
        raise zlib.error("unexpected length")
    if zlib.crc32(out) != checksum:
        raise zlib.error("wrong checksum")
    return out


def _read_block(file, path):
    """Return the next BGZF block of an open file, or None at the end of the file."""
    at = file.tell()

    def fail(reason):
        return BamError(f"{path}: {reason} at byte {at}")

    head = file.read(12)
    if not head:
        return None
    if len(head) < 12:
        raise fail("the file is cut off")
    if head[:4] != _BLOCK_START:
        raise fail("no BGZF block")
    n_extra = head[10] | head[11] << 8
    extra = file.read(n_extra)
    size, i = None, 0
    while i + 4 <= len(extra):
        length = extra[i + 2] | extra[i + 3] << 8
        if extra[i : i + 2] == b"BC" and length == 2 and i + 6 <= len(extra):
            size = (extra[i + 4] | extra[i + 5] << 8) + 1
        i += 4 + length
    if len(extra) < n_extra:
        raise fail("the file is cut off")
    rest = 0 if size is None else size - 12 - n_extra
    if rest < 10:  # an empty deflate stream, the checksum and the length
        raise fail("no valid BGZF block")
    body = file.read(rest)
    if len(body) < rest:
        raise fail("the file is cut off")
    checksum, inflated = struct.unpack("<II", body[-8:])
    try:
        return _inflate(body[:-8], inflated, checksum)
    except zlib.error as error:
        raise fail(f"damaged data ({error})") from error


def _find_index(path):
    candidates = [f"{path}.bai", f"{path}.csi"]
    candidates += [path.with_suffix(".bai"), path.with_suffix(".csi")]
    for candidate in map(Path, candidates):
        if candidate.is_file():
            return candidate
    raise FileNotFoundError(
        f"{path} has no .bai or .csi index next to it. "
        "Sort it by coordinate and index it, for example with samtools."
    )


class _Reference:
    """What the index says about one chromosome. Offsets are virtual."""

    def __init__(self, chunks, meta):
        offsets = np.frombuffer(b"".join(chunks), "<u8").astype(np.uint64)
        self.span = None
        self.records = None
        if len(offsets):
            self.span = int(offsets[0::2].min()), int(offsets[1::2].max())
        if meta is not None:
            first, last, mapped, unmapped = meta
            self.records = mapped + unmapped
            if (self.span is not None) != (self.records > 0):
                raise ValueError("read numbers and positions disagree")
            if self.span is not None and self.span != (first, last):
                # Some programs write the same place in two ways, so only a
                # position outside the stated range is certainly wrong.
                if self.span[0] < first or self.span[1] > last:
                    raise ValueError("positions disagree")
                self.span = first, last
        if self.span is not None and self.span[0] >= self.span[1]:
            raise ValueError("a chromosome ends before it starts")


def _read_index(path):
    """Return the index entries of all chromosomes and the number of unplaced reads."""
    with open(path, "rb") as file:
        data = file.read()
        if data[:2] == b"\x1f\x8b":
            file.seek(0)
            blocks = []
            while (block := _read_block(file, path)) is not None:
                blocks.append(block)
            data = b"".join(blocks)
    try:
        if data[:4] == b"BAI\x01":
            at, special, csi = 4, 37450, False
        elif data[:4] == b"CSI\x01":
            _, depth, n_aux = struct.unpack_from("<3i", data, 4)
            if not 0 <= depth <= 10 or n_aux < 0:
                raise ValueError("invalid settings")
            at, special, csi = 16 + n_aux, ((1 << 3 * (depth + 1)) - 1) // 7 + 1, True
        else:
            raise ValueError("neither BAI nor CSI")
        (n_references,) = _INT.unpack_from(data, at)
        at += 4
        references = []
        for _ in range(n_references):
            (n_bins,) = _INT.unpack_from(data, at)
            at += 4
            chunks, meta = [], None
            for _ in range(n_bins):
                if csi:
                    number, _, n_chunks = _CSI_BIN.unpack_from(data, at)
                    at += _CSI_BIN.size
                else:
                    number, n_chunks = _BIN.unpack_from(data, at)
                    at += _BIN.size
                stop = at + 16 * n_chunks
                if n_chunks < 0 or stop > len(data):
                    raise ValueError("invalid number of chunks")
                if number == special:
                    meta = _SPAN.unpack_from(data, at)
                else:
                    chunks.append(data[at:stop])
                at = stop
            if not csi:
                (n_intervals,) = _INT.unpack_from(data, at)
                at += 4 + 8 * n_intervals
                if n_intervals < 0:
                    raise ValueError("invalid number of intervals")
            if n_bins < 0 or at > len(data):
                raise ValueError("invalid number of bins")
            references.append(_Reference(chunks, meta))
        unplaced = None
        if at + 8 == len(data):
            (unplaced,) = struct.unpack_from("<Q", data, at)
        elif at != len(data):
            raise ValueError("unexpected data at the end")
    except (struct.error, ValueError) as error:
        raise BamError(f"{path}: damaged or incomplete index ({error})") from error
    return references, unplaced


class BamFile:
    """An indexed BAM file. ``names`` and ``sizes`` list its chromosomes in order."""

    def __init__(self, path):
        self.path = Path(os.fspath(path))
        with open(self.path, "rb") as file:
            start = file.read(4)
            if start == b"CRAM":
                raise BamError(f"{self.path}: CRAM is not supported, convert it to BAM")
            if start[:2] != b"\x1f\x8b":
                raise BamError(f"{self.path}: not a BAM file")
            file.seek(0)
            self._read_header(file)
            self._file_size = file.seek(0, os.SEEK_END)
            file.seek(max(self._file_size - len(_END_MARKER), 0))
            if file.read() != _END_MARKER:
                raise BamError(
                    f"{self.path}: the end-of-file marker is missing, so the file may "
                    "be cut off. If it is known to be complete, write it again with "
                    "samtools view -b and index the copy."
                )
        self.index_path = _find_index(self.path)
        self._references, self._unplaced = _read_index(self.index_path)
        if len(self._references) != len(self.names):
            raise self._mismatch(
                f"it lists {len(self._references)} chromosomes, "
                f"the BAM file {len(self.names)}"
            )
        self._used = [i for i, r in enumerate(self._references) if r.span is not None]
        self._checked = {}

    def fail(self, reason):
        return BamError(f"{self.path}: {reason}")

    def _mismatch(self, reason):
        return self.fail(
            f"the index {self.index_path.name} does not fit ({reason}). "
            "Sort the file by coordinate and index it again."
        )

    def _read_header(self, file):
        # Bytes and the file position of each block that starts in them.
        data, starts = bytearray(), []

        def need(stop):
            while len(data) < stop:
                at = file.tell()
                block = _read_block(file, self.path)
                if block is None:
                    raise self.fail("the header is cut off")
                starts.append((len(data), at))
                data.extend(block)

        def integer(at):
            need(at + 4)
            return _INT.unpack_from(data, at)[0]

        need(4)
        if data[:4] != b"BAM\x01":
            raise self.fail("not a BAM file")
        n_text = integer(4)
        if not 0 <= n_text <= _MAX_HEADER:
            raise self.fail("malformed header")
        at = 8 + n_text
        n_references = integer(at)
        at += 4
        self.names, self.sizes = [], []
        for _ in range(n_references):
            n_name = integer(at)
            if not 2 <= n_name <= _MAX_BLOCK:
                raise self.fail("malformed chromosome name in the header")
            size = integer(at + 4 + n_name)
            name = bytes(data[at + 4 : at + 4 + n_name])
            try:
                text = name[:-1].decode()
            except UnicodeDecodeError as error:
                raise self.fail("malformed chromosome name in the header") from error
            if name.find(0) != n_name - 1:
                raise self.fail("malformed chromosome name in the header")
            if size < 0:
                raise self.fail(f"chromosome {text!r} has a negative length")
            self.names.append(text)
            self.sizes.append(size)
            at += 8 + n_name
        if n_references < 0 or len(set(self.names)) != n_references:
            raise self.fail("malformed list of chromosomes in the header")
        # If the header ends with its block, the first record is in the next one.
        starts.append((len(data), file.tell()))
        offset, block = [item for item in starts if item[0] <= at][-1]
        self._first_record = block << 16 | (at - offset)

    def _go_to(self, file, block_at):
        """Move to a block that the index names."""
        if block_at > self._file_size:
            raise self._mismatch("a position after the end of the file")
        file.seek(block_at)
        start = file.read(4)
        if start and start != _BLOCK_START:
            raise self._mismatch("no block at a stated position")
        file.seek(block_at)

    def _pieces(self, file, first, last=None):
        """Yield inflated data between two virtual offsets, or up to the file end."""
        block_at, skip = first >> 16, first & 0xFFFF
        stop_at, stop = (None, 0) if last is None else (last >> 16, last & 0xFFFF)
        self._go_to(file, block_at)
        parts, held = [], 0
        while True:
            at = file.tell()
            if stop_at is not None and (at > stop_at or (at == stop_at and not stop)):
                if at > stop_at:
                    raise self._mismatch("no block at a stated position")
                break
            block = _read_block(file, self.path)
            if block is None:
                if stop_at is not None or skip:
                    raise self._mismatch("a position after the end of the file")
                break
            end = stop if at == stop_at else len(block)
            if skip > end or end > len(block):
                raise self._mismatch("a position after the end of a block")
            parts.append(block[skip:end])
            held += end - skip
            skip = 0
            if at == stop_at:
                break
            if held >= _PIECE:
                yield b"".join(parts)
                parts, held = [], 0
        if held:
            yield b"".join(parts)

    def _next_record(self, file, offset):
        """Return where the next record starts and its chromosome number."""
        block_at, skip = offset >> 16, offset & 0xFFFF
        self._go_to(file, block_at)
        place, data = None, b""
        while len(data) < 8:
            at = file.tell()
            block = _read_block(file, self.path)
            if block is None:
                if data or skip:
                    raise self._mismatch("a position after the end of the file")
                return at << 16, None
            if skip > len(block):
                raise self._mismatch("a position after the end of a block")
            if place is None and skip < len(block):
                place = at << 16 | skip
            data += block[skip:]
            skip = 0
        return place, _INT.unpack_from(data, 4)[0]

    def _check_boundary(self, file, k):
        """Check that nothing lies between the k-th chromosome with reads and the next.

        ``k`` is -1 for the end of the header.
        """
        if k in self._checked:
            return
        end = self._references[self._used[k]].span[1] if k >= 0 else self._first_record
        place, found = self._next_record(file, end)
        if k + 1 < len(self._used):
            expected = self._used[k + 1]
            start = self._references[expected].span[0]
            if found != expected or self._next_record(file, start)[0] != place:
                raise self._mismatch("there are reads that it does not list")
        elif found not in (None, -1):
            raise self._mismatch("there are reads that it does not list")
        self._checked[k] = place

    def records(self, tid):
        """Yield (buffer, offsets, fixed fields) for all records of one chromosome.

        The buffer has eight extra zero bytes, so that eight-byte words can be read
        at any position in a record.
        """
        reference = self._references[tid]
        rank = int(np.searchsorted(self._used, tid))
        with open(self.path, "rb") as file:
            self._check_boundary(file, rank - 1)
            if reference.span is None:
                return
            self._check_boundary(file, rank)
            carry, count, previous = b"", 0, 0
            for piece in self._pieces(file, *reference.span):
                data = carry + piece
                offsets, used = self._record_offsets(data)
                carry = data[used:]
                if not len(offsets):
                    continue
                data += bytes(8)
                fields = _strided(data, RECORD)[offsets]
                self._check_records(data, offsets, fields, tid, previous)
                previous = int(fields["pos"][-1])
                count += len(offsets)
                yield data, offsets, fields
        if carry:
            raise self._mismatch("a chromosome ends inside a record")
        if reference.records is not None and reference.records != count:
            raise self._mismatch(
                f"it lists {reference.records} reads for {self.names[tid]!r}, "
                f"the BAM file has {count}"
            )

    def _record_offsets(self, data):
        # A record only says where the next one starts, so this cannot be vectorized.
        offsets, at, last = [], 0, len(data) - 4
        append, unpack = offsets.append, _INT.unpack_from
        while at <= last:
            size = unpack(data, at)[0]
            if not _FIXED - 4 < size <= _MAX_RECORD:
                raise self.fail(f"malformed record with a length of {size}")
            following = at + 4 + size
            if following > last + 4:
                break
            append(at)
            at = following
        return np.array(offsets, dtype=np.int64), at

    def _check_records(self, data, offsets, fields, tid, previous):
        if np.any(fields["tid"] != tid):
            raise self._mismatch("a chromosome contains reads of another one")
        name, cigar = fields["l_name"].astype(np.int64), fields["n_cigar"]
        bases = fields["l_seq"].astype(np.int64)
        length = _FIXED - 4 + name + 4 * cigar.astype(np.int64)
        length += (bases + 1) // 2 + bases
        if np.any((name < 1) | (bases < 0) | (length > fields["size"])):
            raise self.fail("malformed record with fields longer than the record")
        if np.any(_strided(data, "u1")[offsets + _FIXED + name - 1]):
            raise self.fail("malformed read name")
        pos = fields["pos"]
        if pos.min() < 0 or pos.max() >= self.sizes[tid]:
            raise self.fail(f"a read lies outside chromosome {self.names[tid]!r}")
        if pos[0] < previous or np.any(pos[1:] < pos[:-1]):
            raise self.fail("the reads are not sorted by coordinate")
        mate = fields["mate_tid"]
        if mate.min() < -1 or mate.max() >= len(self.names):
            raise self.fail("malformed record with an unknown mate chromosome")
        if fields["mate_pos"].min() < -1:
            raise self.fail("malformed record with a negative mate position")

    def reference_lengths(self, data, offsets, fields):
        """Reference bases that each alignment covers. Clipped bases do not count."""
        words = _strided(data, "<u4")
        first = offsets + _FIXED + fields["l_name"]
        n = fields["n_cigar"].astype(np.int64)
        out = np.zeros(len(n), dtype=np.int64)
        for rows in (np.flatnonzero(n == 1), np.flatnonzero(n > 1)):
            if not len(rows):
                continue
            k = n[rows]
            stops = np.cumsum(k)
            within = np.arange(stops[-1]) - np.repeat(stops - k, k)
            cigar = words[np.repeat(first[rows], k) + 4 * within]
            operation = cigar & 15
            if operation.max() > _LAST_OPERATION:
                raise self.fail("malformed CIGAR")
            covered = np.where(_ON_REFERENCE[operation], cigar >> 4, 0)
            out[rows] = np.add.reduceat(covered.astype(np.int64), stops - k)
        return out

    def count_other_records(self, used):
        """Count records on the chromosomes not in ``used`` and those without one.

        They are all read, because the index has no checksum for its numbers.
        """
        total = 0
        for tid in set(range(len(self.names))) - set(used):
            total += sum(len(offsets) for _, offsets, _ in self.records(tid))
        last = len(self._used) - 1
        with open(self.path, "rb") as file:
            self._check_boundary(file, last)
            carry, unplaced = b"", 0
            for piece in self._pieces(file, self._checked[last]):
                data = carry + piece
                offsets, stop = self._record_offsets(data)
                carry = data[stop:]
                if np.any(_strided(data + bytes(4), "<i4")[offsets + 4] != -1):
                    raise self.fail("the reads are not sorted by coordinate")
                unplaced += len(offsets)
        if carry:
            raise self.fail("the file ends inside a record")
        if self._unplaced is not None and self._unplaced != unplaced:
            raise self._mismatch(
                f"it lists {self._unplaced} reads without a position, "
                f"the BAM file has {unplaced}"
            )
        return total + unplaced


def _strided(data, dtype):
    """View a buffer as overlapping items, one starting at every byte."""
    dtype = np.dtype(dtype)
    return np.ndarray((len(data) - dtype.itemsize + 1,), dtype, data, 0, (1,))


def name_keys(data, offsets, fields):
    """Return two 64-bit hashes of each read name, computed over eight-byte words.

    Mates are found by comparing both hashes, with their positions and flags.
    """
    words = _strided(data, "<u8")
    length = fields["l_name"].astype(np.int64) - 1
    start = offsets + _FIXED
    first = length.astype(np.uint64) * np.uint64(0x9E3779B97F4A7C15)
    second = length.astype(np.uint64) ^ np.uint64(0xC2B2AE3D27D4EB4F)
    rows = np.arange(len(length))
    for at in range(0, int(length.max(initial=0)), 8):
        rows = rows[length[rows] > at]
        unused = np.clip(8 - (length[rows] - at), 0, 8) * 8
        word = words[start[rows] + at] << unused.astype(np.uint64)
        mixed = (first[rows] ^ word) * np.uint64(0xFF51AFD7ED558CCD)
        first[rows] = mixed ^ (mixed >> np.uint64(33))
        mixed = (second[rows] + word) * np.uint64(0xC4CEB9FE1A85EC53)
        second[rows] = mixed ^ (mixed >> np.uint64(29))
    return first, second
