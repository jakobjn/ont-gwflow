"""Read delivered uBAM and uCRAM files, and identify their reads whatever the container format.

This file uses only the standard library, because a Task runs its text with the Python of its image.
Python decodes uBAM itself. For uCRAM, samtools converts the file to BAM on the way.
"""

import contextlib
import gzip
import hashlib
import io
import json
import os
import shutil
import struct
import subprocess
import sys
import tempfile
import threading
import zlib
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
    """One read. Each tag value starts with its type. Integers have one form, whatever their stored size."""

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
                log.seek(0)
                message = log.read().decode(errors="replace").strip()
                raise UnreadableError(f"samtools stopped with {message[-500:] or failed}")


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
    return Record(name, flag, length, sequence, data[middle:end], tags(data, end))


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


def main(descriptor):
    """Compare the files of a run with the identity that `validate` gave it."""
    with open(descriptor) as stream:
        run = json.load(stream)
    found = ReadSet()
    for path in run["files"].values():
        with io.BufferedReader(HashedFile(path), BUFFER) as stream, open_reads(stream) as (_, reads):
            for record in reads:
                found.add(record)
    if found.identity() != run["identity"]["records"]:
        sys.exit(f"The delivered reads are not the ones that were validated.\n"
                 f"Expected {run['identity']['records']}\nFound    {found.identity()}")
    print(json.dumps(found.identity(), indent=2))


if __name__ == "__main__":
    main(sys.argv[1])
