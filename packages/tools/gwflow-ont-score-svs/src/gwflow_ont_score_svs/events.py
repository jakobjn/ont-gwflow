"""Read the large variants of a VCF, place them in regions, and count what a scorer decided about each.

A Task runs the text of this file, followed by that of a scorer, with the Python of its image. So it uses only the standard library.
"""

import array
import bisect
import collections
import csv
import gzip
import itertools
import json
import math
import os
import re
import subprocess
import sys
from dataclasses import dataclass, field

BASES = re.compile("[ACGTNRYSWKMBDHV]+", re.IGNORECASE)  # GRCh38 has a few bases such as B, which a VCF can repeat or replace by N.
STARTS_OF_SIZES = 100, 1000, 10_000, 100_000
NEAR = 2000  # A variant outside the confident regions, but at most this far from one, can still match one that is inside.
RESULTS = {"found": "truth_tp", "missed": "truth_fn", "true": "calls_tp", "false": "calls_fp", "outside_confident": "outside_confident"}
GENOTYPES = "right", "wrong", "missing", "not_compared"
COLUMNS = "side", "result", "refined", "genotype", "chromosome", "start", "end", "type", "length", "id", "called_as", "strata"  # Of the table of events


def fail(message):
    sys.exit(f"The callset cannot be scored: {message}")


def opened(path):
    with open(path, "rb") as stream:
        compressed = stream.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if compressed else open(path)


class Regions:
    """Sorted regions that do not overlap, and how many bases they have before any position. Positions count from 0, and an end is not a part."""

    def __init__(self, spans):
        self.starts, self.ends, self.before = (collections.defaultdict(lambda: array.array("q")) for _ in range(3))
        for chromosome, start, end in spans:
            starts, ends = self.starts[chromosome], self.ends[chromosome]
            if starts and start < starts[-1]:
                fail("the regions of a BED file are not sorted")
            if ends and start <= ends[-1]:
                ends[-1] = max(end, ends[-1])
            elif end > start:
                starts.append(start)
                ends.append(end)
        for chromosome, starts in self.starts.items():
            lengths = (end - start for start, end in zip(starts, self.ends[chromosome]))
            self.before[chromosome].extend(itertools.accumulate(lengths, initial=0))

    @classmethod
    def read(cls, path):
        with opened(path) as lines:
            fields = (line.split("\t") for line in lines if line.strip() and not line.startswith(("#", "track", "browser")))
            return cls((chromosome, int(start), int(end)) for chromosome, start, end, *_ in fields)

    def until(self, chromosome, position):
        index = bisect.bisect_right(self.starts[chromosome], position) - 1
        if index < 0:
            return 0
        start, end = self.starts[chromosome][index], self.ends[chromosome][index]
        return self.before[chromosome][index] + min(position, end) - start

    def covered(self, chromosome, start, end):
        """How many bases of a span are in the regions."""
        return self.until(chromosome, end) - self.until(chromosome, max(start, 0)) if chromosome in self.starts else 0

    def common(self, other):
        """How many bases these regions share with others."""
        return sum(other.covered(chromosome, *span) for chromosome in self.starts for span in zip(self.starts[chromosome], self.ends[chromosome]))


class Genome:
    """The bases of an uncompressed FASTA file with an index."""

    def __init__(self, path):
        self.stream = open(path, "rb")
        with open(f"{path}.fai") as index:
            self.contigs = {name: tuple(map(int, numbers)) for name, *numbers in (line.split("\t") for line in index)}

    def bases(self, chromosome, start, end):
        length, offset, width, line = self.contigs[chromosome]
        start, end = max(start, 0), min(end, length)
        self.stream.seek(offset + start // width * line + start % width)
        lines = end // width - start // width  # How many ends of lines are between the two positions.
        return self.stream.read(max(end - start, 0) + lines * (line - width)).replace(b"\n", b"").replace(b"\r", b"").decode().upper()


@dataclass(slots=True)
class Event:
    """One alternative allele. `start` and `end` hold the changed bases of the reference, so they are equal for an insertion."""

    side: str
    chromosome: str
    start: int
    end: int
    type: str
    length: int
    copies: int | None  # How many of two copies have it. None if the genotype does not say. One copy of one is two of two.
    id: str
    ref: str | None = None  # With the base before the change. None if the caller does not give the bases.
    alt: str | None = None
    phase: str = "0|1"
    called_as: str = ""
    result: str = ""
    refined: bool = False
    genotype: str = ""
    strata: list = field(default_factory=list)

    @property
    def place(self):
        """The changed bases, or the two bases around an insertion."""
        return self.chromosome, *((self.start - 1, self.start + 1) if self.start == self.end else (self.start, self.end))

    def mostly_in(self, regions):
        """Whether at least half of the variant is in the regions."""
        chromosome, start, end = self.place
        return 2 * regions.covered(chromosome, start, end) >= end - start

    def within_one_region_of(self, regions):
        """The rule of GIAB for the truth: the variant and the base before it are inside one region."""
        starts, start = regions.starts.get(self.chromosome, ()), max(self.start - 1, 0)
        index = bisect.bisect_right(starts, start) - 1
        return index >= 0 and self.end <= regions.ends[self.chromosome][index]


# A merged callset names the callers of each record in CALLERS.
DEPTH_CALLERS = {"qdnaseq", "cnvpytor", "spectre"}


class Reader:
    """Reads the events of one VCF. `taken` counts what was left out."""

    def __init__(self, side, accepted, min_length, leave_out_read_depth=False):
        self.side, self.accepted, self.min_length, self.leave_out_read_depth = side, set(accepted), min_length, leave_out_read_depth
        self.taken = dict.fromkeys(["records", "not_accepted", "no_alternative", "shorter", "without_length"], 0) | {"without_truth": [], "read_depth": 0, "not_a_copy": 0, "far": 0}
        self.without_truth, self.names = collections.Counter(), collections.Counter()

    def read(self, path):
        with opened(path) as lines:
            for line in lines:
                if line.startswith("#"):
                    continue
                chromosome, position, name, ref, alts, _, passed, info, *sample = line.rstrip("\n").split("\t")
                if len(sample) > 2:
                    fail("it has more than one sample")
                self.taken["records"] += 1
                if not self.accepted.issuperset(passed.split(";")):
                    self.taken["not_accepted"] += 1
                    continue
                alts = alts.split(",")
                genotype = dict(zip(sample[0].split(":"), sample[1].split(":"))).get("GT", ".") if sample else "."
                numbers = re.split("[/|]", genotype)
                chosen = sorted({int(number) for number in numbers if number not in (".", "0")})
                if not chosen and self.side == "truth":
                    self.taken["no_alternative"] += 1
                    continue
                info = dict(item.partition("=")[::2] for item in info.split(";"))
                for number in chosen or range(1, len(alts) + 1):
                    if alts[number - 1] == "*":
                        continue  # The record of a deletion that covers the place says the rest.
                    event = self.event(chromosome, int(position), ref, alts[number - 1], info)
                    if event:
                        event.copies, event.phase = genotype_of(str(number), numbers, "|" in genotype)
                        key = f"{chromosome}:{event.start}:{event.type}:{event.length}"
                        self.names[key] += 1
                        event.id = f"{key}:{self.names[key]}"
                        event.called_as = name
                        yield event
        self.taken["without_truth"] = [{"type": kind, "count": count} for kind, count in sorted(self.without_truth.items())]

    def event(self, chromosome, position, ref, alt, info):
        """The event of one allele, or None if it is left out."""
        if BASES.fullmatch(alt) and info.get("SVTYPE") not in ("INV", "BND"):
            if max(len(ref), len(alt)) <= self.min_length:
                return self.leave_out("shorter")
            ref, alt, position = trimmed(ref, alt, position)
            kind, length = "DEL" if len(ref) > len(alt) else "INS", abs(len(ref) - len(alt))
            start = position if ref[0] == alt[0] else position - 1
            end = position - 1 + len(ref)
        else:
            kind = stated_type(alt, info)
            if kind not in ("DEL", "INS", "DUP"):
                self.without_truth[kind] += 1
                return None
            start, end, length = stated_span(kind, position, info)
            ref = alt = None
            if length <= 0:
                return self.leave_out("without_length")
        if length < self.min_length:
            return self.leave_out("shorter")
        if self.leave_out_read_depth and "CALLERS" in info and DEPTH_CALLERS.issuperset(info["CALLERS"].split(",")):
            return self.leave_out("read_depth")
        return Event(self.side, chromosome, start, end, kind, length, None, "", ref, alt)

    def leave_out(self, reason):
        self.taken[reason] += 1


def stated_type(alt, info):
    """The type of an allele without bases."""
    if "[" in alt or "]" in alt:
        return "BND"
    return (info.get("SVTYPE") or alt.strip("<>")).partition(":")[0] or "unknown"


def stated_span(kind, position, info):
    """The start, the end, and the length of an allele without bases. The length is 0 if the record states none."""
    length = info.get("SVLEN", ".").partition(",")[0]
    length = 0 if length in ("", ".") else abs(int(length))
    if kind == "INS":
        return position, position, length
    end = int(info["END"]) if info.get("END", ".") != "." else position + length
    return position, end, end - position


def trimmed(ref, alt, position):
    """Remove the bases that both alleles share, but leave each at least one base, which is the shared one before the change where there is one."""
    before = max(len(os.path.commonprefix([ref, alt])) - 1, 0)
    ref, alt = ref[before:], alt[before:]
    after = min(len(os.path.commonprefix([ref[::-1], alt[::-1]])), len(ref) - 1, len(alt) - 1)
    return ref[:len(ref) - after], alt[:len(alt) - after], position + before


def genotype_of(number, numbers, phased):
    """How many of two copies have an allele, and its genotype in a form that shows only this allele."""
    copies = numbers.count(number)
    if copies == len(numbers):
        return 2, "1|1"
    if "." in numbers:
        return None, "0|1"
    if phased and copies:
        return copies, "|".join("1" if one == number else "0" for one in numbers)
    return copies, "0|1"


def size_names(min_length):
    """The first length of each row, and its name."""
    starts = [min_length, *(start for start in STARTS_OF_SIZES if start > min_length)]
    return [(start, f"{start}-{end - 1}" if end else f"{start}+") for start, end in zip(starts, [*starts[1:], None])]


def judge(event, confident, matched):
    """The result of an event, which depends on where it is. An event without a result only helps others to match."""
    if event.side == "truth":
        return ("found" if matched else "missed") if event.within_one_region_of(confident) else ""
    return ("true" if matched else "false") if event.mostly_in(confident) else "outside_confident"


def compared_genotype(truth_copies, call_copies):
    """Compare the copies of all calls that match a variant with those of all variants of the truth that match them."""
    if None in call_copies:
        return "missing"
    return "right" if sum(truth_copies) == sum(call_copies) else "wrong"


def ratio(true, false, nothing):
    if true + false == 0:
        return {"value": None, "reason": nothing}
    return {"value": round(true / (true + false), 6), "reason": None}


def write_scores(document, taken, events, types, confident, strata, refines):
    """Write the scores document, and a table with the result of every event that has one."""
    events = [event for event in events if event.result]
    sizes = size_names(document["min_length"])
    bases = {"all": confident.common(confident)}
    for name in strata:
        regions = Regions.read(f"strata/{name}")
        bases[name] = regions.common(confident)
        for event in events:
            if event.mostly_in(regions):
                event.strata.append(name)

    counts = collections.Counter()
    for event in events:
        size = next(name for start, name in reversed(sizes) if event.length >= start)
        columns = [RESULTS[event.result]]
        if event.refined:
            columns.append(f"{RESULTS[event.result]}_refined")
        if event.genotype:
            columns.append(f"genotype_{event.genotype}")
        counts.update(itertools.product(("all", *event.strata), (event.type,), ("all", size), columns))

    columns = [*RESULTS.values(), "truth_tp_refined", "calls_tp_refined", *(f"genotype_{name}" for name in GENOTYPES)]
    document["truth_chromosomes"] = [chromosome for chromosome, starts in confident.starts.items() if starts]
    document["input"] = taken
    document["rows"] = [
        {"stratum": stratum, "type": kind, "size": size, "confident_bases": bases[stratum],
         **{name: None if name.endswith("_refined") and not refines else counts[stratum, kind, size, name] for name in columns},
         "recall": ratio(*(counts[stratum, kind, size, name] for name in ("truth_tp", "truth_fn")), "no truth variants to score"),
         "precision": ratio(*(counts[stratum, kind, size, name] for name in ("calls_tp", "calls_fp")), "no calls to score")}
        for stratum in bases for kind in types for size in ("all", *(name for _, name in sizes))
    ]
    with open("scores.json", "w") as stream:
        json.dump(document, stream, indent=2)
        stream.write("\n")
    with gzip.open("events.tsv.gz", "wt") as stream:
        print(*COLUMNS, sep="\t", file=stream)
        for event in events:
            values = {name: getattr(event, name) for name in COLUMNS} | {"refined": "yes" if event.refined else "no", "strata": ",".join(event.strata)}
            print(*(value if value != "" else "." for value in values.values()), sep="\t", file=stream)
