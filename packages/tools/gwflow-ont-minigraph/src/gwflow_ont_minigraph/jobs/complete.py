"""Print the GAF of minigraph with everything that vg needs to project it, one line for each read.

minigraph leaves out the bases that it did not align, the base qualities, and all tags. This script takes them from the reads,
which must be in the same order as in the GAF. It also replaces the segments of the graph with the nodes of its index.
"""

import json
import re
import subprocess
import sys
import zlib
from contextlib import contextmanager
from itertools import groupby

STEP = re.compile(rb"([<>])([^<>]+)")


@contextmanager
def output_of(*command):
    with subprocess.Popen(command, stdout=subprocess.PIPE) as process:
        yield process.stdout
    if process.returncode:
        sys.exit(f"{' '.join(command)} failed")


with open("graph.segments.tsv", "rb") as table:
    NODE_LENGTH = int(next(table).split(b"\t")[1])
    SEGMENTS = {name: (int(first), int(length)) for name, first, length in (line.split(b"\t") for line in table)}


def place(path, start, end):
    """The nodes that a stretch of a path covers, and the number of bases to skip in the first of them."""
    nodes, skipped, position = [], 0, 0
    for strand, name in STEP.findall(path):
        if name not in SEGMENTS:
            sys.exit(f"The GAF names the segment {name.decode()}, which is not in the index of the graph")
        first_node, length = SEGMENTS[name]
        low, high = max(start - position, 0), min(end - position, length)
        position += length
        if low >= high:
            continue
        if strand == b"<":
            low, high = length - high, length - low
        first, last = low // NODE_LENGTH, (high - 1) // NODE_LENGTH
        if strand == b">":
            numbers, offset = range(first, last + 1), low - first * NODE_LENGTH
        else:
            numbers, offset = range(last, first - 1, -1), min((last + 1) * NODE_LENGTH, length) - high
        if not nodes:
            skipped = offset
        nodes += [b"%b%d" % (strand, first_node + number) for number in numbers]
    return b"".join(nodes), skipped


class Alignment:
    def __init__(self, fields):
        _, length, start, end, _, path, _, path_start, path_end, matches, columns, quality, *tags = fields
        self.length, self.start, self.end, self.matches = int(length), int(start), int(end), int(matches)
        self.columns, self.quality = columns, quality
        self.span = int(path_end) - int(path_start)
        self.nodes, self.skipped = place(path, int(path_start), int(path_end))
        self.tags = {tag[:2]: tag[5:] for tag in tags}

    def differences(self, bases):
        """The `cs` tag of the whole read. vg takes the bases of the read from it, and expects unaligned ends as insertions.

        minigraph writes `ds`, which is `cs` with brackets around bases that make an indel ambiguous.
        """
        ends = [b"+" + end if end else b"" for end in (bases[:self.start], bases[self.end:])]
        return self.tags[b"ds"].translate(None, b"[]").upper().join(ends)

    def supplementary(self):
        """One entry of vg's `sa` tag: nodes, offset, CIGAR string, mapping quality, and score."""
        ends = [b"%dS" % size if size else b"" for size in (self.start, self.length - self.end)]
        return b"%b,%d,%b,%b,%d;" % (self.nodes, self.skipped, self.tags[b"cg"].join(ends), self.quality, self.matches)


def carried(bases, qualities, tags):
    """All tags of a read in one that vg passes on unseen, after a checksum of the read. Alone, vg would drop RG, and take the
    `fn` of Oxford Nanopore for the other read of a pair. vg ends a tag at a tab or a space."""
    text = b"\t".join(tags)
    for character in b"%\t ":
        text = text.replace(b"%c" % character, b"%%%02X" % character)
    return b"zt:Z:%d,%b" % (zlib.crc32(qualities, zlib.crc32(bases)), text)


def completed(name, bases, qualities, tags, alignments):
    end = [b"bq:Z:" + qualities, carried(bases, qualities, tags)]
    if not alignments:
        return [name, b"%d\t0\t%d\t*\t*\t0\t0\t0\t0\t0\t255\tcs:Z:+%b" % (len(bases), len(bases), bases), *end]
    best, *others = sorted(alignments, key=lambda alignment: -alignment.matches)
    if best.length != len(bases):
        sys.exit(f"The GAF was made from another version of read {name.decode()}")
    if others:
        end.append(b"sa:Z:" + b"".join(alignment.supplementary() for alignment in others))
    return [name, b"%d\t%d\t%d\t+\t%b\t%d\t%d\t%d\t%d\t%b\t%b\tAS:i:%d" % (
        len(bases), best.start, best.end, best.nodes, best.skipped + best.span, best.skipped, best.skipped + best.span,
        best.matches, best.columns, best.quality, best.matches), b"cs:Z:" + best.differences(bases), *end]


def read_group(reads, run):
    """The ID of the first read group. The header of the result describes only that one."""
    for line in reads:
        if line.startswith(b"@RG\t"):
            return next(field for field in line.rstrip(b"\n").split(b"\t") if field.startswith(b"ID:"))[3:]
        if not line.startswith(b"@"):
            break
    sys.exit(f"{run} has no read group")


count = {"reads": 0, "aligned_to_graph": 0}
groups = set()
with output_of("bgzip", "--decompress", "--stdout", "graph.gaf.gz") as gaf:
    grouped = groupby((line.rstrip(b"\n").split(b"\t") for line in gaf), key=lambda fields: fields[0])
    waiting, records = next(grouped, (None, None))
    for run in sys.argv[1:]:
        with output_of("samtools", "view", "--with-header", f"{run}.bam") as reads:
            group = read_group(reads, run)
            if group in groups:
                sys.exit(f"{run} has the same read group as another run")
            groups.add(group)
            for line in reads:
                if line.startswith(b"@"):
                    continue
                fields = line.rstrip(b"\n").split(b"\t")
                name, bases, qualities = fields[0], fields[9], fields[10]
                tags = [tag for tag in fields[11:] if not tag.startswith(b"RG:")] + [b"RG:Z:" + group]
                alignments = []
                if name == waiting:
                    alignments = [Alignment(fields) for fields in records]
                    waiting, records = next(grouped, (None, None))
                count["reads"] += 1
                count["aligned_to_graph"] += bool(alignments)
                sys.stdout.buffer.write(b"\t".join(completed(name, bases, qualities, tags, alignments)) + b"\n")
    if waiting is not None:
        sys.exit(f"The GAF was made from other reads, or in another order. It has {waiting.decode()} where the reads do not.")
with open("counts.json", "w") as file:
    json.dump(count, file)
