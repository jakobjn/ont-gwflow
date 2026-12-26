"""Invent a male person with one structural variant of each type, and align his reads with minimap2. Nothing here is real.

Several packages have these files in their example. Write them again with

    PYTHONPATH=tests python3 tests/synthetic_svs.py "$(./dev image gwflow-ont-minimap2 | tail -1)" DIRECTORY...

A directory that has a graph.gfa.gz gets a new one too.
"""

import gzip
import random
import shutil
import sys
import tempfile
from pathlib import Path

from in_image import in_image

source = random.Random("structural variants")
GENOME = {name: "".join(source.choices("ACGT", k=length))
          for name, length in {"chr1": 32000, "chr2": 14000, "chrX": 12000, "chrY": 8000}.items()}
INSERTED = {name: "".join(source.choices("ACGT", k=length)) for name, length in {"chr1": 400, "chrY": 200}.items()}

# Each chromosome of the person is a list of inserted bases, and of pieces (chromosome, start, end), which are reversed if they start at their end.
PERSON = [
    # A deletion of 300 bases, an insertion of 400, a tandem duplication of 1500, and a deletion of 40, which is too short for a structural variant
    [("chr1", 0, 4000), ("chr1", 4300, 7500), INSERTED["chr1"], ("chr1", 7500, 12500), ("chr1", 11000, 21000), ("chr1", 21040, 32000)],
    # The same insertion, an inversion of 2000 bases, and one half of a translocation
    [("chr1", 0, 7500), INSERTED["chr1"], ("chr1", 7500, 16000), ("chr1", 18000, 16000), ("chr1", 18000, 26000), ("chr2", 7000, 14000)],
    [("chr2", 0, 7000), ("chr1", 26000, 32000)],
    # A deletion of 120 bases
    [("chr2", 0, 3000), ("chr2", 3120, 14000)],
    # A deletion of 150 bases, and an insertion of 200, on his only chrX and chrY
    [("chrX", 0, 5000), ("chrX", 5150, 12000)],
    [("chrY", 0, 4000), INSERTED["chrY"], ("chrY", 4000, 8000)],
]
REFERENCE = [[(name, 0, len(sequence))] for name, sequence in GENOME.items()]
# A person with a balanced translocation, and a normal copy of both chromosomes. It joins two pieces in the direction of the reference, or turns one around.
TRANSLOCATED = {
    "same direction": [[("chr1", 0, 26000), ("chr2", 7000, 14000)], [("chr2", 0, 7000), ("chr1", 26000, 32000)], *REFERENCE[:2]],
    "turned around": [[("chr1", 0, 26000), ("chr2", 7000, 0)], [("chr1", 32000, 26000), ("chr2", 7000, 14000)], *REFERENCE[:2]],
}
FILES = "genome.fa", "genome.fa.fai", "alignment.bam", "alignment.bam.bai"


def reverse_complement(bases):
    return bases[::-1].translate(str.maketrans("ACGT", "TGCA"))


def assemble(pieces, genome=GENOME):
    """The bases of one chromosome of a person."""
    return "".join(
        piece if isinstance(piece, str) else genome[piece[0]][piece[1]:piece[2]] if piece[1] < piece[2]
        else reverse_complement(genome[piece[0]][piece[2]:piece[1]]) for piece in pieces)


def with_errors(bases, rate, errors):
    """A copy with substitutions, insertions, and deletions of single bases."""
    return "".join(base if errors.random() >= rate else errors.choice(("", base + errors.choice("ACGT"), errors.choice("ACGT"))) for base in bases)


def reads(person=PERSON, depth=10, length=5000, rate=0.01, genome=GENOME):
    """Pairs of a name and the bases of a read, at even distances on each chromosome. Every second one is of the other strand."""
    errors = random.Random("errors")
    step = length // depth
    for copy, pieces in enumerate(person):
        sequence = assemble(pieces, genome)
        for number, start in enumerate(range(step - length, len(sequence), step)):
            bases = sequence[max(start, 0):start + length]
            if len(bases) >= 1000:
                yield f"{copy}.{number}", with_errors(reverse_complement(bases) if number % 2 else bases, rate, errors)


def align(image, directory, reads, sample="S1", genome=GENOME):
    """Write genome.fa and the alignment of the reads, each with its index, like the pipeline does. Return the paths by name."""
    directory.mkdir(exist_ok=True)
    (directory / "genome.fa").write_text("".join(f">{name}\n{sequence}\n" for name, sequence in genome.items()))
    (directory / "reads.fastq").write_text("".join(f"@{name}\n{bases}\n+\n{'I' * len(bases)}\n" for name, bases in reads))
    in_image(image, directory, f"""samtools faidx genome.fa
minimap2 -a -x lr:hq -t 2 -R '@RG\\tID:R1\\tSM:{sample}' -Y --secondary=no genome.fa reads.fastq 2> minimap2.log |
    samtools sort --no-PG --write-index -o alignment.bam##idx##alignment.bam.bai -""")
    return {name: directory / name for name in FILES}


def damaged(bam):
    """The content of a BAM file with one block that cannot be read. Its end is complete."""
    content = bytearray(bam.read_bytes())
    middle = len(content) * 2 // 3
    content[middle:middle + 1000] = bytes(1000)
    return bytes(content)


def graph():
    """The genome as a graph in the format of minigraph, with the deletion and the insertion of chr1 as known variants."""
    lines, links, number = [], [], 0

    def segment(name, start, sequence, rank):
        nonlocal number
        number += 1
        lines.append(f"S\ts{number}\t{sequence}\tLN:i:{len(sequence)}\tSN:Z:{name}\tSO:i:{start}\tSR:i:{rank}")
        return f"s{number}"

    def link(first, second, rank):
        links.append(f"L\t{first}\t+\t{second}\t+\t0M\tSR:i:{rank}\tL1:i:0\tL2:i:0")

    for name, sequence in GENOME.items():
        ends = [0, 4000, 4300, 7500, len(sequence)] if name == "chr1" else [0, len(sequence)]
        backbone = [segment(f"GRCh38#0#{name}", start, sequence[start:end], 0) for start, end in zip(ends, ends[1:])]
        for first, second in zip(backbone, backbone[1:]):
            link(first, second, 0)
        if name == "chr1":
            link(backbone[0], backbone[2], 1)
            inserted = segment("HG00001#1#contig", 7200, INSERTED[name], 1)
            link(backbone[2], inserted, 1)
            link(inserted, backbone[3], 1)
    return "\n".join([*lines, *links, ""])


if __name__ == "__main__":
    image, *directories = sys.argv[1:]
    with tempfile.TemporaryDirectory() as temporary:
        for path in align(image, Path(temporary), reads()).values():
            for directory in directories:
                shutil.copy(path, directory)
    for path in (Path(directory, "graph.gfa.gz") for directory in directories):
        if path.exists():
            path.write_bytes(gzip.compress(graph().encode(), mtime=0))
