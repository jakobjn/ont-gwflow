"""Write genome.fa and the alignment of this example again: invented reads without errors, of a male person.

    PYTHONPATH=tests python3 packages/tools/gwflow-ont-longcalld/example/make_alignment.py "$(./dev image gwflow-ont-read-qc | tail -1)"

The variants are in `COPIES` and `MOSAIC`. A variant is (chromosome, bases before it, deleted bases, inserted bases).
"""

import random
import sys
from pathlib import Path

from in_image import alignment, in_image

HERE = Path(__file__).resolve().parent
source = random.Random("longcalld example")
GENOME = {name: "".join(source.choices("ACGT", k=length)) for name, length in
          {"chr1": 15000, "chrX": 5000, "chrY": 3000, "chrM": 2000}.items()}


def snv(name, start):
    reference = GENOME[name][start]
    return name, start, 1, "ACGT"["ACGT".index(reference) - 1]


def deletion(name, start, length):
    return name, start, length, ""


def insertion(name, start, length):
    return name, start, 0, "".join(random.Random(f"{name} {start}").choices("ACGT", k=length))


BOTH = [insertion("chr1", 9200, 6)]
COPIES = {
    "chr1": [[*BOTH, *(snv("chr1", start) for start in range(1000, 14001, 1000)),
              deletion("chr1", 4500, 49), deletion("chr1", 7600, 50)],
             [*BOTH, *(snv("chr1", start) for start in range(1500, 14001, 2000)), insertion("chr1", 10300, 300), insertion("chr1", 12300, 30)]],
    "chrX": [[snv("chrX", 2000), deletion("chrX", 3000, 80)]],
    "chrY": [[snv("chrY", 1500)]],
    "chrM": [[snv("chrM", 1000)]],
}
# These are in 2 of 5 reads of the first copy of their chromosome, and so in about a fifth of all reads of chr1.
MOSAIC = [snv("chr1", 3300), deletion("chr1", 5700, 200), insertion("chr1", 8300, 35)]
DEPTH = {"chr1": 16, "chrX": 16, "chrY": 16, "chrM": 40}  # Of each copy
READ_LENGTH = 4000


def read(name, start, end, variants):
    """The CIGAR and the bases of a read from `start` to `end`. It has the variants that are not near its ends."""
    cigar, bases, position = [], [], start

    def add(length, operation):
        if length and cigar and cigar[-1][1] == operation:
            cigar[-1][0] += length
        elif length:
            cigar.append([length, operation])

    for _, at, deleted, inserted in sorted(variant for variant in variants if start + 20 < variant[1] and variant[1] + variant[2] < end - 20):
        bases += GENOME[name][position:at], inserted
        same = min(deleted, len(inserted))
        add(at - position + same, "M")
        add(deleted - same, "D")
        add(len(inserted) - same, "I")
        position = at + deleted
    add(end - position, "M")
    return "".join(f"{length}{operation}" for length, operation in cigar), "".join([*bases, GENOME[name][position:end]])


def records(genome=COPIES, mosaic=MOSAIC):
    """Reads at even distances. Every second one is on the reverse strand."""
    for name, copies in genome.items():
        for copy, variants in enumerate(copies):
            step = READ_LENGTH // DEPTH[name]
            for number, start in enumerate(range(step - READ_LENGTH, len(GENOME[name]), step)):
                start, end = max(start, 0), min(start + READ_LENGTH, len(GENOME[name]))
                if end - start < 500:
                    continue
                extra = [variant for variant in mosaic if variant[0] == name] if copy == 0 and number % 5 < 2 else []
                cigar, bases = read(name, start, end, variants + extra)
                yield f"{name}.{copy}.{number}", number % 2 * 16, name, start + 1, 60, cigar, "*", 0, 0, bases, "I" * len(bases)


if __name__ == "__main__":
    (HERE / "genome.fa").write_text("".join(f">{name}\n{sequence}\n" for name, sequence in GENOME.items()))
    bam, bai = alignment(sys.argv[1], HERE, list(records()), [(name, len(sequence)) for name, sequence in GENOME.items()])
    in_image(sys.argv[1], HERE, "samtools faidx genome.fa")
    bam.rename(HERE / "alignment.bam")
    bai.rename(HERE / "alignment.bam.bai")
