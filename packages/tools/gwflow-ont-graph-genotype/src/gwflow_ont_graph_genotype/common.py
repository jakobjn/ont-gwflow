"""What the programs of this package share. The text of this file comes before the text of each of them."""

import csv
import gzip
import json
import re
import subprocess
import sys
from collections import namedtuple
from dataclasses import dataclass

import pysam

EXAMINE = "examine"  # The status of a record that the graph is asked about
FLANK = 1000  # Bases of the reference on both sides of a call, for its reads, and to find its place in the graph
ROLL = 10_000  # The farthest that the place of an allele is moved
END_MARKER = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")  # The empty last block of a file of bgzip
NO_GRAPH = b"The graph does not have this chromosome\n"  # What stands in place of the graph of a chromosome that it lacks
OPEN_BASES = str.maketrans(dict.fromkeys("BDHKMRSVWY", "N"))  # GRCh38 leaves a few bases open, such as B for C, G, or T.
REFUSED = 3  # The exit status for a reason that names no person and no variant, so the job log can have it

Window = namedtuple("Window", ["contig", "start", "end", "record", "region", "reason", "status"])
Answer = namedtuple("Answer", ["record", "status", "copies", "ploidy", "quality", "reads", "allele_reads"], defaults=[None] * 5)


class Refused(Exception):
    pass


@dataclass(frozen=True, slots=True)
class Allele:
    """The change of a record. In a repeat, the same change can be written at any place from `low` to `high`, which count from 0."""

    contig: str
    low: int
    high: int
    old: str  # The reference from `low` to `high`
    new: str  # The same with the change
    unit: str  # The inserted or deleted bases, and empty for any other change

    @classmethod
    def read(cls, genome, contig, position, ref, alt):
        """The change of a record in a VCF file."""
        start, ref, alt = int(position) - 1, plain(ref), plain(alt)
        end = start + len(ref)
        while ref and alt and ref[-1] == alt[-1]:
            ref, alt, end = ref[:-1], alt[:-1], end - 1
        while ref and alt and ref[0] == alt[0]:
            ref, alt, start = ref[1:], alt[1:], start + 1
        unit = "" if ref and alt else ref or alt
        before = plain(genome.fetch(contig, max(0, start - ROLL), start))
        after = plain(genome.fetch(contig, end, min(end + ROLL, genome.get_reference_length(contig))))
        left = matching(unit[::-1], before[::-1])
        right = matching(unit, after)
        before, after = before[len(before) - left:], after[:right]
        return cls(contig, start - left, end + right, before + ref + after, before + alt + after, unit)


    @property
    def window(self):
        """The part of the contig that is looked at. Its end can be after that of the contig."""
        return max(0, self.low - FLANK), self.high + FLANK


def matching(unit, bases):
    """How many of the bases continue the repeat of a unit."""
    number = 0
    while unit and number < len(bases) and bases[number] == unit[number % len(unit)]:
        number += 1
    return number


def plain(bases):
    """The bases in upper case, with N for each one that the reference leaves open."""
    return bases.upper().translate(OPEN_BASES)


def records(name):
    """The records of a callset, as fields."""
    with gzip.open(name, "rt") as lines:
        for line in lines:
            if not line.startswith("#"):
                yield line.rstrip("\n").split("\t")


def table(path, record):
    """The rows of a table that a program of this package wrote."""
    with open(path, newline="") as lines:
        return [record(*row) for row in list(csv.reader(lines, delimiter="\t"))[1:]]


def write_table(path, record, rows):
    with open(path, "w", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(record._fields)
        writer.writerows(["." if value is None else value for value in row] for row in rows)


def chosen(contig, genome):
    """The changes to examine on a contig by record, in the order of their places."""
    names = {window.record for window in table("windows.tsv", Window) if (window.contig, window.status) == (contig, EXAMINE)}
    alleles = {fields[2]: Allele.read(genome, *fields[:2], *fields[3:5]) for fields in records("calls.vcf.gz") if fields[2] in names} if names else {}
    if alleles.keys() != names:
        raise Refused("The callset does not have all calls of the list of windows")
    return dict(sorted(alleles.items(), key=lambda item: (item[1].low, item[1].high, item[0])))


def start(main):
    """Run a program, and end with its own status for a reason that the job log can have."""
    try:
        main(**json.loads(sys.argv[1]))
    except Refused as reason:
        print(reason, file=sys.stderr)
        sys.exit(REFUSED)
