"""Invent reads of a mitochondrial genome and of its copies in the nucleus. The only real part is the public reference sequence."""

import random

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def molecule(reference, changes=(), deletion=None):
    """The circular sequence with other bases at some positions, and without the bases between two positions. Positions count from 1, as in a VCF.

    A deletion whose end is before its start goes over the end of the reference.
    """
    bases = list(reference)
    for position, base in changes:
        bases[position - 1] = base
    if deletion:
        start, end = deletion
        return "".join(bases[:start - 1] + bases[end:] if start < end else bases[end:start - 1])
    return "".join(bases)


def reads(name, sequence, number, length=(8000, 16000), methylated=False, circular=True, seed=1):
    """FASTQ records from both strands of a sequence, with random errors that fit the quality of each base, and the methylation tags of a basecaller."""
    source = random.Random(f"{name} {seed}")
    records = []
    for index in range(number):
        size = min(source.randint(*length), len(sequence))
        start = source.randrange(len(sequence) if circular else len(sequence) - size + 1)
        bases = (sequence * 2)[start:start + size].replace("N", "")
        if index % 2:
            bases = bases.translate(COMPLEMENT)[::-1]
        qualities = source.choices([15, 20, 30, 40], [1, 3, 10, 10], k=len(bases))
        bases = "".join(source.choice("ACGT") if source.random() < 10 ** (-quality / 10) else base for base, quality in zip(bases, qualities))
        records.append(f"@{name}_{index} {methylation(bases, methylated)}\n{bases}\n+\n{''.join(chr(quality + 33) for quality in qualities)}\n")
    return records


def methylation(bases, methylated):
    skips, skipped = [], 0
    for index, base in enumerate(bases):
        if base == "C":
            if bases[index + 1:index + 2] == "G":
                skips.append(skipped)
                skipped = 0
            else:
                skipped += 1
    return f"MM:Z:C+m?{''.join(f',{skip}' for skip in skips)};\tML:B:C{''.join(',250' if methylated else ',5' for _ in skips)}"


def nuclear_copy(reference, start, end, changes=()):
    """A piece of the mitochondrial genome inside a sequence that is not mitochondrial."""
    source = random.Random(3)
    around = ["".join(source.choices("ACGT", k=3000)) for _ in range(2)]
    return around[0] + molecule(reference, changes)[start:end] + around[1]
