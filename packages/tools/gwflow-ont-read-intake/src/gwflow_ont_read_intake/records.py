"""Read delivered uBAM and uCRAM files, identify their reads whatever the container format, and filter them.

This file uses only the standard library, because a Task runs its text with the Python of its image.
Python decodes uBAM itself. For uCRAM, samtools converts the file to BAM on the way.
"""

import contextlib
import gzip
import hashlib
import io
import json
import math
import os
import shutil
import struct
import subprocess
import sys
import tempfile
import threading
import zlib
from collections import Counter, defaultdict
from typing import NamedTuple

BUFFER = 1 << 20
# Unaligned reads never need a reference. This keeps htslib from asking a server for one.
NO_REFERENCE = {"REF_PATH": "/nonexistent", "REF_CACHE": "/nonexistent"}

FIXED = struct.Struct("<iiBBHHHIiii")
UNMAPPED = 0x4
INTEGERS = {ord(kind): struct.Struct(f"<{code}") for kind, code in zip("cCsSiI", "bBhHiI")}
SIZES = {ord(kind): size for kind, size in zip("AcCsSiIf", (1, 1, 1, 2, 2, 4, 4, 4))}


class UnreadableError(Exception):
    """The file cannot be decoded to its end."""


class AlignedError(Exception):
    """The file holds aligned reads, or reads taken from an alignment."""


class Record(NamedTuple):
    """One read. Each tag value starts with its type. Integers have one form, whatever their stored size.

    `data` is the whole read as BAM stores it.
    """

    data: bytes
    name: bytes
    flag: int
    length: int
    sequence: bytes
    quality: bytes
    tags: dict


class HashedFile(io.RawIOBase):
    """A file that keeps the checksum and the end of what is read, so that one pass is enough."""

    def __init__(self, path):
        self.file = open(path, "rb", buffering=0)
        self.sha256 = hashlib.sha256()
        self.end = b""

    def readable(self):
        return True

    def readinto(self, buffer):
        count = self.file.readinto(buffer)
        data = memoryview(buffer)[:count]
        self.sha256.update(data)
        self.end = (self.end + bytes(data[-64:]))[-64:]
        return count

    def close(self):
        self.file.close()
        super().close()


@contextlib.contextmanager
def open_reads(stream, samtools=("samtools",)):
    """Yield the header text and an iterator over the records of a buffered uBAM or uCRAM file."""
    convert = samtools_view(stream, samtools) if stream.peek(4).startswith(b"CRAM") else contextlib.nullcontext(stream)
    with convert as compressed, gzip.GzipFile(fileobj=compressed) as decompressed:
        bam = io.BufferedReader(decompressed, BUFFER)
        yield header(bam), records(bam)


@contextlib.contextmanager
def samtools_view(stream, samtools):
    """Convert a stream to BAM. Piping the file in keeps its path out of the container that runs samtools."""
    with tempfile.TemporaryFile() as log:
        process = subprocess.Popen([*samtools, "view", "--uncompressed", "--no-PG", "-"], env=os.environ | NO_REFERENCE,
                                   stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=log)

        def feed():
            with contextlib.suppress(BrokenPipeError), process.stdin:
                shutil.copyfileobj(stream, process.stdin, BUFFER)

        feeder = threading.Thread(target=feed)
        feeder.start()
        try:
            yield process.stdout
        finally:
            ended = not process.stdout.read(1)
            process.stdout.close()
            if not ended:
                process.terminate()
            failed = process.wait()
            feeder.join()
            if ended and failed:
                raise UnreadableError(f"samtools stopped with {last_words(log) or failed}")


def last_words(log):
    log.seek(0)
    return log.read().decode(errors="replace").strip()[-500:]


@contextlib.contextmanager
def decoding():
    try:
        yield
    except (EOFError, OSError, zlib.error, struct.error, LookupError, ValueError) as error:
        raise UnreadableError(str(error)) from error


def exactly(stream, size):
    data = stream.read(size)
    if len(data) != size:
        raise UnreadableError("it ends too early")
    return data


def integer(stream):
    return int.from_bytes(exactly(stream, 4), "little")


@decoding()
def header(bam):
    if exactly(bam, 4) != b"BAM\1":
        raise UnreadableError("it is not a BAM file")
    text = exactly(bam, integer(bam)).rstrip(b"\0").decode()
    if integer(bam):
        raise AlignedError("its header lists reference sequences")
    return text


def records(bam):
    with decoding():
        while bam.peek(1):
            yield parse(exactly(bam, integer(bam)))


def parse(data):
    """Take one BAM record apart. The fields that only an alignment gives a meaning are left out."""
    _, _, name_size, _, _, cigar, flag, length, _, _, _ = FIXED.unpack_from(data)
    name_end = FIXED.size + name_size
    name = data[FIXED.size:name_end - 1]
    if b"\n" in name:
        raise ValueError("a read name has a line break")
    if not flag & UNMAPPED:
        raise AlignedError(f"read {name.decode(errors='replace')} is not marked as unaligned")
    start = name_end + 4 * cigar
    middle = start + (length + 1) // 2
    end = middle + length
    sequence = data[start:middle]
    if length % 2:  # The SAM specification leaves the last four bits undefined.
        sequence = sequence[:-1] + bytes([sequence[-1] & 0xF0])
    return Record(data, name, flag, length, sequence, data[middle:end], tags(data, end))


def tags(data, offset):
    found = {}
    while offset < len(data):
        tag, kind, start = data[offset:offset + 2], data[offset + 2], offset + 3
        if kind in b"ZH":
            offset = data.index(0, start) + 1
        elif kind == ord("B"):
            offset = start + 5 + SIZES[data[start]] * int.from_bytes(data[start + 1:start + 5], "little")
        else:
            offset = start + SIZES[kind]
        if offset > len(data):
            raise ValueError("a tag runs past the end of its read")
        found[tag] = b"i%d" % INTEGERS[kind].unpack_from(data, start)[0] if kind in INTEGERS else data[start - 1:offset]
    return found


class ReadSet:
    """Identify a set of reads by their number and content.

    The digest is the sum of one hash for each read. It does not depend on the order of the reads, or on how
    they are divided into files, and the sets of several files can be added. It covers what an unaligned read has:
    name, flag, bases, qualities, and tags. It guards against accidents, not against forgery.
    """

    def __init__(self):
        self.count = self.bases = self.total = 0

    def add(self, record):
        content = hashlib.blake2b(struct.pack("<BHI", len(record.name), record.flag, record.length), digest_size=32)
        content.update(b"".join((record.name, record.sequence, record.quality)))
        content.update(b"".join(tag + value for tag, value in sorted(record.tags.items())))
        self.count += 1
        self.bases += record.length
        self.total += int.from_bytes(content.digest())

    def __iadd__(self, other):
        self.count += other.count
        self.bases += other.bases
        self.total += other.total
        return self

    def identity(self):
        return {"count": self.count, "bases": self.bases, "digest": f"{self.total % (1 << 256):064x}"}


def read_quality(record):
    """The mean Q-score that the basecaller gave a read in its `qs` tag, or None without a usable tag."""
    value = record.tags.get(b"qs", b"")
    if not value.startswith(b"f"):
        return None
    quality, = struct.unpack("<f", value[1:])
    return quality if math.isfinite(quality) else None


class ReadMetrics:
    """Count reads and bases in steps of 100 bases of read length, and in steps of 0.1 of quality."""

    def __init__(self):
        self.lengths = Counter()
        self.by_length = defaultdict(lambda: [0, 0])  # The reads and bases of each step, by its lowest value
        self.by_quality = defaultdict(lambda: [0, 0])

    def add(self, length, quality):
        self.lengths[length] += 1
        for step in (self.by_length[length // 100 * 100], self.by_quality[int(quality * 10) / 10]):
            step[0] += 1
            step[1] += length

    def summary(self):
        """The part of the metrics document that describes one set of reads. Its schema is in gwflow_ont_samples."""
        bases = {length: length * reads for length, reads in self.lengths.items()}
        return {
            "reads": self.lengths.total(),
            "bases": sum(bases.values()),
            "read_n50": halfway(bases),
            "median_read_quality": halfway({quality: reads for quality, (reads, _) in self.by_quality.items()}),
            "by_length": rows(self.by_length),
            "by_quality": rows(self.by_quality),
        }


def rows(steps):
    return [{"from": start, "reads": reads, "bases": bases} for start, (reads, bases) in sorted(steps.items())]


def halfway(weights):
    """The greatest value for which the values from there up hold half of the total weight, or 0 without values."""
    half, reached = sum(weights.values()) / 2, 0
    for value in sorted(weights, reverse=True):
        reached += weights[value]
        if reached >= half:
            return value
    return 0


def joint_header(paths):
    """Join the headers of the files of one run. Of lines with the same ID, only the first is kept."""
    lines = {}
    for path in paths:
        with open(path, "rb", BUFFER) as stream, open_reads(stream) as (text, _):
            for line in text.splitlines():
                if not line.startswith("@HD\t"):
                    lines.setdefault(line_id(line), line)
    return "\n".join(["@HD\tVN:1.6\tSO:unknown", *lines.values(), ""])


def line_id(line):
    """The type and ID of a header line, or the whole line if it has no ID."""
    kind, *fields = line.split("\t")
    for field in fields:
        if field.startswith("ID:"):
            return kind, field
    return line


@contextlib.contextmanager
def write_bam(path, header, threads):
    """Yield a function that writes one record. samtools compresses them with several threads."""
    command = ["samtools", "view", "--bam", "--no-PG", "--threads", str(threads), "--output", path, "-"]
    # samtools warns that this stream has no end-of-file marker, so its messages are shown only if it fails.
    with tempfile.TemporaryFile() as log, subprocess.Popen(command, stdin=subprocess.PIPE, stderr=log) as process:
        stopped = False
        try:
            with process.stdin as stream:
                text = header.encode()
                stream.write(b"BAM\1" + struct.pack("<I", len(text)) + text + bytes(4))
                yield lambda record: stream.write(struct.pack("<I", len(record.data)) + record.data)
        except BrokenPipeError:
            stopped = True
        if process.wait() or stopped:
            reason = last_words(log) or f"exit status {process.returncode}"
            sys.exit(f"samtools could not write {path}: {reason}")


def main(descriptor, min_read_quality, threads):
    """Write the reads of a run that reach the cut-off, if all its reads are the ones that `validate` saw."""
    with open(descriptor) as stream:
        run = json.load(stream)
    paths = run["files"].values()
    found, before, after = ReadSet(), ReadMetrics(), ReadMetrics()
    with write_bam("reads.bam", joint_header(paths), threads) as write:
        for path in paths:
            with open(path, "rb", BUFFER) as stream, open_reads(stream) as (_, reads):
                for record in reads:
                    found.add(record)
                    if (quality := read_quality(record)) is None:
                        sys.exit(f"Read {record.name.decode(errors='replace')} has no mean Q-score, so it was not validated.")
                    before.add(record.length, quality)
                    if quality >= min_read_quality:
                        after.add(record.length, quality)
                        write(record)
    expected = run["identity"].get("records")  # Reads that another Task made have none.
    if expected and found.identity() != expected:
        sys.exit(f"The delivered reads are not the ones that were validated.\nExpected {expected}\nFound    {found.identity()}")
    write_json("records.json", found.identity())
    write_json("metrics.json", {"schema_version": 1, "run_id": run["identity"]["run_id"], "min_read_quality": min_read_quality,
                                "before_filter": before.summary(), "after_filter": after.summary()})


def write_json(path, document):
    with open(path, "w") as stream:
        stream.write(json.dumps(document, indent=2) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]), int(sys.argv[3]))
