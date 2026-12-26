"""What all programs of this package need. A Task puts this text in front of each program."""

import json
import re
import subprocess
import sys
from bisect import bisect_right
from contextlib import contextmanager
from itertools import groupby
from pathlib import Path

REFUSED = 3  # The exit status for a reason that names no person and no variant, so the job log can have it
END_MARKER = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")  # The empty last block of a file of bgzip
PARENTS = "mother", "father"
AROUND = 10
AUTOSOMES = [f"chr{number}" for number in range(1, 23)]


class Refused(Exception):
    pass


def run(main):
    try:
        main(json.loads(sys.argv[1]))
    except Refused as reason:
        print(reason)
        sys.exit(REFUSED)


def refuse_incomplete(path):
    with open(path, "rb") as file:
        file.seek(-min(len(END_MARKER), file.seek(0, 2)), 2)
        if file.read() != END_MARKER:
            raise Refused("A compressed file is incomplete: it has no end marker")


@contextmanager
def decompressed(path, **options):
    """The lines of a compressed file. A damaged one is an error, and never a shorter file."""
    refuse_incomplete(path)
    with subprocess.Popen(["bgzip", "--decompress", "--stdout", path], stdout=subprocess.PIPE, **options) as process:
        yield process.stdout
        for _ in process.stdout:  # A reader that needs only the start must not look like a damaged file.
            pass
    if process.returncode:
        raise Refused("A compressed file cannot be read to its end")


@contextmanager
def compressed(path):
    """Write text through bgzip."""
    with open(path, "wb") as output, subprocess.Popen(["bgzip", "--stdout"], stdin=subprocess.PIPE, stdout=output, text=True) as process:
        yield process.stdin
    if process.returncode:
        raise RuntimeError(f"bgzip could not write {path}")


class ByContig:
    """The lines of a sorted file, contig by contig in the order in which they are asked for, as lists of fields."""

    def __init__(self, path):
        self.file = decompressed(path, text=True)
        lines = (line.rstrip("\n").split("\t") for line in self.file.__enter__() if line[0] != "#")
        self.contigs = groupby(lines, key=lambda fields: fields[0])
        self.next = next(self.contigs, None)

    def of(self, contig):
        """The lines of a contig. Read them to the end before the next contig."""
        if self.next is None or self.next[0] != contig:
            return
        yield from self.next[1]
        self.next = next(self.contigs, None)

    def close(self):
        if self.next is not None:
            raise Refused("Two files of the family have different contigs, or another order of them")
        self.file.__exit__(None, None, None)


class Places:
    """Sorted places without overlap, such as those of callable.bed.gz."""

    def __init__(self, places=()):
        self.starts, self.ends = [], []
        for start, end in places:
            if self.ends and start <= self.ends[-1]:
                self.ends[-1] = max(self.ends[-1], end)
            else:
                self.starts.append(start)
                self.ends.append(end)

    def contain(self, start, end):
        """Whether one of them has all of this place. An insertion has no base of its own, so the two beside it count."""
        if start == end:
            start, end = max(start - 1, 0), end + 1
        number = bisect_right(self.starts, start) - 1
        return number >= 0 and end <= self.ends[number]

    def around(self, start, end):
        """The one that has all of this place, give or take a few bases."""
        number = bisect_right(self.starts, start + AROUND) - 1
        return (self.starts[number], self.ends[number]) if number >= 0 and end <= self.ends[number] + AROUND else None

    def covered(self, start, end):
        """How many bases of this place they have."""
        bases, number = 0, max(bisect_right(self.starts, start) - 1, 0)
        while number < len(self.starts) and self.starts[number] < end:
            bases += max(min(end, self.ends[number]) - max(start, self.starts[number]), 0)
            number += 1
        return bases


def read_contigs(path):
    """The length of each contig in the header of a callset, in its order."""
    lengths = {}
    with decompressed(path, text=True) as lines:
        for line in lines:
            if not line.startswith("##"):
                break
            if found := re.match("##contig=<ID=([^,>]+),length=([0-9]+)", line):
                lengths[found[1]] = int(found[2])
    return lengths


def read_document(path):
    document = json.loads(Path(path).read_text())
    if document["schema_version"] != 1:
        raise Refused("A document has a schema version that this Task does not know")
    return document


def write_document(path, document):
    Path(path).write_text(json.dumps(document, indent=2, allow_nan=False) + "\n")


def info_of(text):
    return dict(item.partition("=")[::2] for item in text.split(";"))


def value_of(fields, name):
    """A value of the sample in a line of a callset, or a dot."""
    keys = fields[8].split(":")
    return fields[9].split(":")[keys.index(name)] if name in keys else "."


def copies_of(findings):
    """The copies of each chromosome, or None where the number is unclear."""
    return {row["name"]: row["copies"] for row in findings["copies"]}
