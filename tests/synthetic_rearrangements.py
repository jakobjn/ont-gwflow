"""Invent a person with chromosomes that are put together in another way. Nothing here is real.

Severus uses reads of at least 7000 bases, and leaves out what is within 10,000 bases of the end of a chromosome. So these chromosomes and reads are longer than
those of synthetic_svs.py. gwflow-ont-severus has a small person in its example. Write it again with

    python3 tests/synthetic_rearrangements.py "$(./dev image gwflow-ont-minimap2 | tail -1)" packages/tools/gwflow-ont-severus/example
"""

import random
import shutil
import sys
import tempfile
from pathlib import Path

from synthetic_svs import FILES, align, reads

source = random.Random("rearrangements")
GENOME = {name: "".join(source.choices("ACGT", k=length)) for name, length in {"chr1": 80000, "chr2": 80000, "chr3": 150000, "chr4": 90000, "chrX": 50000}.items()}

WHOLE = {name: [(name, 0, len(sequence))] for name, sequence in GENOME.items()}
# The other copy of the chromosomes that changed
INVERSION = {"chr4": [("chr4", 0, 30000), ("chr4", 60000, 30000), ("chr4", 60000, 90000)]}
TRANSLOCATION = {"chr1": [("chr1", 0, 40000), ("chr2", 30000, 80000)], "chr2": [("chr2", 0, 30000), ("chr1", 40000, 80000)]}
# 60,000 to 80,000 is lost, 80,000 to 100,000 is turned around, and 100,000 to 110,000 moved behind 130,000.
COMPLEX = {"chr3": [("chr3", 0, 60000), ("chr3", 100000, 80000), ("chr3", 110000, 130000), ("chr3", 100000, 110000), ("chr3", 130000, 150000)]}


def person(*changes, chromosomes=tuple(GENOME)):
    """Both copies of each chromosome, of which the second one has the changes, and a deletion of 300 bases near each end.

    Everybody has such deletions, and they are no rearrangements. Severus 1.7 needs them here. It sorts the breakpoints of a chromosome by direction, and then joins
    neighbors in this list. So it mixes up the two directions of an event if no other breakpoint lies on either side.
    """
    second = WHOLE.copy()
    for change in changes:
        second |= change
    return [*(WHOLE[name] for name in chromosomes), *([part for piece in second[name] for part in with_deletions(*piece)] for name in chromosomes)]


def with_deletions(name, start, end):
    parts = []
    for place in (12000, len(GENOME[name]) - 12300):
        if start < place < end:
            parts.append((name, start, place))
            start = place + 300
    return [*parts, (name, start, end)]


def write_files(image, directory, person, depth=10):
    return align(image, directory, reads(person, depth=depth, length=15000, genome=GENOME), genome=GENOME)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=Path.home() / ".cache/ont-gwflow") as work:
        GENOME = {name: GENOME[name] for name in TRANSLOCATION}
        for path in write_files(Path(sys.argv[1]), Path(work), person(TRANSLOCATION, chromosomes=TRANSLOCATION), depth=5).values():
            shutil.copy(path, sys.argv[2])
