"""Write small BAM files and indexes for tests. Not part of the package.

Blocks can be made very small, so that records and read pairs are split between
them, and records can be changed freely to make malformed files.
"""

import re
import struct
import zlib

END_MARKER = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
OPERATIONS = "MIDNSHP=X"


def cigar_width(cigar, operations="MDN=X"):
    parts = re.findall(rf"(\d+)([{OPERATIONS}])", cigar)
    return sum(int(n) for n, operation in parts if operation in operations)


def record(name, flag, tid, pos, mapq, cigar, mate_tid=-1, mate_pos=-1, sequence=True):
    """Encode one alignment. Positions are zero-based."""
    parts = re.findall(rf"(\d+)([{OPERATIONS}])", cigar)
    n_bases = cigar_width(cigar, "MIS=X") if sequence else 0
    body = struct.pack(
        "<iiBBHHHiiii",
        tid,
        pos,
        len(name) + 1,
        mapq,
        0,
        len(parts),
        flag,
        n_bases,
        mate_tid,
        mate_pos,
        0,
    )
    body += name.encode() + b"\0"
    for n, operation in parts:
        body += struct.pack("<I", int(n) << 4 | OPERATIONS.index(operation))
    body += b"\x11" * ((n_bases + 1) // 2) + b"\xff" * n_bases
    return struct.pack("<i", len(body)) + body


def block(data, level=6):
    """Encode one BGZF block. Level 0 gives a length that depends on len(data) only."""
    engine = zlib.compressobj(level, zlib.DEFLATED, -15)
    packed = engine.compress(data) + engine.flush()
    head = b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0"
    head += struct.pack("<H", len(packed) + 25)
    return head + packed + struct.pack("<II", zlib.crc32(data), len(data))


def header(chroms, text="@HD\tVN:1.6\tSO:coordinate\n"):
    out = b"BAM\x01" + struct.pack("<i", len(text)) + text.encode()
    out += struct.pack("<i", len(chroms))
    for name, size in chroms.items():
        out += struct.pack("<i", len(name) + 1) + name.encode() + b"\0"
        out += struct.pack("<i", size)
    return out


def compress(data, block_size, level=6):
    """Return the BGZF file and a function from data to virtual offsets."""
    out, starts = bytearray(), []
    for at in range(0, len(data), block_size):
        starts.append(len(out))
        out += block(data[at : at + block_size], level)
    starts.append(len(out))
    return bytes(
        out
    ) + END_MARKER, lambda at: starts[at // block_size] << 16 | at % block_size


def index_bytes(chroms, spans, unplaced, kind="bai", metadata=True):
    """Encode an index with one bin per chromosome.

    ``spans`` has first offset, last offset, mapped and unmapped reads, or None.
    """
    csi = kind == "csi"
    out = b"CSI\x01" + struct.pack("<3i", 14, 5, 0) if csi else b"BAI\x01"
    out += struct.pack("<i", len(chroms))
    for span in spans:
        if span is None:
            out += struct.pack("<i", 0)
        else:
            entries = [(0, span[:2])]
            if metadata:
                entries.append((37450, span))
            out += struct.pack("<i", len(entries))
            for number, values in entries:
                out += struct.pack("<I", number)
                out += struct.pack("<Q", 0) if csi else b""
                out += struct.pack("<i", len(values) // 2)
                out += struct.pack(f"<{len(values)}Q", *values)
        out += b"" if csi else struct.pack("<i", 0)
    if metadata:
        out += struct.pack("<Q", unplaced)
    return compress(out, 60000)[0] if csi else out


def write_bam(
    path,
    chroms,
    records,
    block_size=65280,
    level=6,
    index="bai",
    metadata=True,
    counts=None,
):
    """Write encoded records in the given order, and an index that describes them.

    ``counts`` replaces the numbers of reads in the index.
    """
    data = bytearray(header(chroms))
    ranges, unplaced = {}, 0
    for item in records:
        tid, _, _, _, _, _, flag = struct.unpack_from("<iiBBHHH", item, 4)
        start = len(data)
        data += item
        if tid < 0:
            unplaced += 1
            continue
        old = ranges.get(tid, [start, 0, 0, 0])
        unmapped = bool(flag & 4)
        ranges[tid] = [old[0], len(data), old[2] + (not unmapped), old[3] + unmapped]
    packed, offset = compress(bytes(data), block_size, level)
    path.write_bytes(packed)
    spans = []
    for tid in range(len(chroms)):
        if tid in ranges:
            first, last, mapped, unmapped = ranges[tid]
            spans.append((offset(first), offset(last), mapped, unmapped))
        else:
            spans.append(None)
    if index:
        encoded = index_bytes(chroms, spans, unplaced, index, metadata)
        path.with_name(f"{path.name}.{index}").write_bytes(encoded)
    return path


def sort_key(item):
    tid, pos = struct.unpack_from("<ii", item, 4)
    return (tid < 0, tid, pos)
