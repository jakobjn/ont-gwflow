"""Invent reads of people whose haplotypes are those of the pangenome in synthetic_graph.py. Nothing here is real."""

import random

import synthetic_graph as graph

COMPLEMENT = str.maketrans("ACGT", "TGCA")
# Locityper learns the depth and the errors of the reads in a region without repeats, so the genome has one more chromosome.
BACKGROUND = "chr3"


def genome(length=60_000):
    """The genome of the pangenome and the background, by contig."""
    return graph.GENOME | {BACKGROUND: "".join(random.Random("background").choices("ACGT", weights=[3, 2, 2, 3], k=length))}


def fasta(sequences):
    return "".join(f">{name}\n{bases}\n" for name, bases in sequences.items())


def reads(name, copies, sequences, depth=10, length=6000, errors=0.01, leave_out=()):
    """FASTQ records of a person from both strands of every contig but those in `leave_out`.

    `copies` has the haplotype of each copy, such as ("A", 1). `depth` is that of one copy, and `length` the mean of the reads.
    """
    source = random.Random(f"{name} {copies}")
    records = []
    for contig, bases in sequences.items():
        for sample, number in copies if contig not in leave_out else ():
            sequence = graph.haplotype(sample, number, contig) if contig in graph.VARIANTS else bases
            for _ in range(round(depth * len(sequence) / length)):
                size = min(round(source.gauss(length, length / 5)), len(sequence))
                # Some reads go over the ends, so that the depth is even.
                start = source.randint(-size // 2, len(sequence) - size // 2)
                read = "".join(changed(base, source, errors) for base in sequence[max(start, 0):start + size])
                if source.random() < 0.5:
                    read = read.translate(COMPLEMENT)[::-1]
                records.append(f"@{name}_{len(records)}\n{read}\n+\n{'5' * len(read)}\n")
    return "".join(records)


def changed(base, source, errors):
    """The base as the sequencer reads it: sometimes another one, sometimes two, and sometimes none."""
    if source.random() >= errors:
        return base
    return source.choice([source.choice("ACGT"), base + source.choice("ACGT"), ""])
