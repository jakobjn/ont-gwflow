"""Divide what remains of some regions, after others are left out, into windows for measuring the depth.

Usage: windows.py PARAMETERS, where PARAMETERS is a JSON object with the names of the region files in regions/ and the sizes.
"""

import gzip
import json
import platform
import sys
from collections import defaultdict
from pathlib import Path


def read_regions(names):
    """The regions of all files together, sorted and merged by chromosome, and the chromosomes in each file."""
    found, chromosomes = defaultdict(list), {}
    for name in names:
        own = defaultdict(list)
        for number, line in enumerate(lines(Path("regions", name)), start=1):
            if line.strip() and not line.startswith(("#", "track", "browser")):
                try:
                    chromosome, start, end, *_ = line.rstrip("\n").split("\t")
                    own[chromosome].append((int(start), int(end)))
                except ValueError:
                    sys.exit(f"{name}: line {number} is not that of a BED file")
        for chromosome, regions in own.items():
            found[chromosome] += regions
        chromosomes[name] = own.keys()
    return {chromosome: merge(sorted(regions)) for chromosome, regions in found.items()}, chromosomes


def lines(path):
    with path.open("rb") as file:
        compressed = file.read(2) == b"\x1f\x8b"
    with (gzip.open if compressed else open)(path, "rt") as file:
        yield from file


def merge(regions):
    merged = []
    for start, end in regions:
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(end, merged[-1][1])
        else:
            merged.append([start, end])
    return merged


def subtract(regions, excluded):
    """The parts of the regions that no excluded region touches. Both lists are sorted and merged."""
    first = 0
    for start, end in regions:
        while first < len(excluded) and excluded[first][1] <= start:
            first += 1
        for left, right in excluded[first:]:
            if left >= end:
                break
            if left > start:
                yield start, left
            start = right
        if start < end:
            yield start, end


def divide(start, end, size, smallest):
    """Equal windows of at most `size` bases. A part shorter than `smallest` gives none."""
    length = end - start
    if length < smallest:
        return
    number = -(-length // size)
    for index in range(number):
        yield start + length * index // number, start + length * (index + 1) // number


def misfits(contigs, included, excluded_chromosomes):
    """What shows that the region files are not for this reference."""
    for chromosome, regions in included.items():
        if chromosome not in contigs:
            yield f"{chromosome} is not in the reference"
        elif regions[-1][1] > contigs[chromosome]:
            yield f"a region ends at {chromosome}:{regions[-1][1]}, after the end of {chromosome} at {contigs[chromosome]}"
    for name, chromosomes in excluded_chromosomes.items():
        if not chromosomes & included.keys():
            yield f"{name} has no region on {', '.join(included)}, so it leaves nothing out"


def main(parameters):
    contigs = {name: int(length) for name, length, *_ in map(str.split, Path("reference.fa.fai").read_text().splitlines())}
    included, _ = read_regions(parameters["included"])
    excluded, excluded_chromosomes = read_regions(parameters["excluded"])
    if problems := [*misfits(contigs, included, excluded_chromosomes)]:
        sys.exit("\n".join(problems))
    windows = {contig: [window for part in subtract(included[contig], excluded.get(contig, []))
                        for window in divide(*part, parameters["window_size"], parameters["min_window_size"])]
               for contig in contigs if contig in included}
    if empty := [contig for contig, found in windows.items() if not found]:
        sys.exit(f"no window is left on {', '.join(empty)}")
    with Path("depth_regions.bed").open("w") as bed:
        bed.writelines(f"{contig}\t{start}\t{end}\n" for contig, found in windows.items() for start, end in found)
    summary = {contig: {"windows": len(found), "bases": sum(end - start for start, end in found)} for contig, found in windows.items()}
    Path("summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    Path("versions.json").write_text(json.dumps({"python": platform.python_version()}) + "\n")


main(json.loads(sys.argv[1]))
