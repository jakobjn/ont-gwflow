"""Write the example's inputs again: a small genome, and the alignment of invented reads in the form of a published GIAB file.

Usage: make_alignment.py SAMTOOLS..., where the arguments are a command that runs samtools.
"""

import random
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODEL = "dna_r10.4.1_e8.2_400bps_sup@v5.0.0"
RUN = "0123456789abcdef0123456789abcdef01234567"
GROUP = f"{RUN}_{MODEL}"
COMPLEMENT = str.maketrans("ACGT", "TGCA")
UNMAPPED, REVERSE, SECONDARY, DUPLICATE, SUPPLEMENTARY = 4, 16, 256, 1024, 2048


def invent():
    """The genome, and the reads as the sequencer gave them: name, bases, qualities, and tags."""
    source = random.Random("giab reset example")
    genome = {"chr1": "N" * 100 + "".join(source.choices("ACGT", k=1900)), "chrM": "".join(source.choices("ACGT", k=500))}
    reads = []
    for number in range(20):
        bases = "".join(source.choices("ACGT", k=500))
        cytosines = bases.count("C")
        reads.append({
            "name": f"read-{number:02}", "bases": bases, "qualities": "".join(chr(33 + source.randint(2, 40)) for _ in bases),
            # The last four reads are below Q9, so they do not count for the depth.
            "tags": [f"qs:f:{8.5 if number >= 16 else 14.5}", "ns:i:70000", "ts:i:10", "mx:i:2", "ch:i:300", f"MN:i:{len(bases)}",
                     "MM:Z:C+h?" + ",0" * cytosines + ";C+m?" + ",0" * cytosines + ";",
                     "ML:B:C," + ",".join(str(source.randint(0, 255)) for _ in range(2 * cytosines)), f"RG:Z:{GROUP}"]})
    return genome, reads


def record(read, flag, position, cigar, *tags, cut=None):
    """One line of an alignment. A reverse read is stored as its reverse complement, but MM and ML still describe the read as it was sequenced."""
    bases, qualities = read["bases"], read["qualities"]
    if flag & REVERSE:
        bases, qualities = bases.translate(COMPLEMENT)[::-1], qualities[::-1]
    if cut:
        bases, qualities = bases[cut], qualities[cut]
    if flag & SECONDARY:
        bases = qualities = "*"
    place = ("*", 0, 0, "*") if flag & UNMAPPED else ("chr1", position, 60, cigar)
    return "\t".join(map(str, [read["name"], flag, *place, "*", 0, 0, bases, qualities, *read["tags"], *tags]))


def alignment(genome, reads):
    """Forward and reverse reads, a duplicate, an unaligned read, and one read with a supplementary and a secondary record too."""
    aligner = "NM:i:3", "ms:i:900", "AS:i:900", "nn:i:0", "tp:A:P", "cm:i:80", "s1:i:480", "s2:i:0", "de:f:0.006", "rl:i:0", "HP:i:1", "PS:i:101"
    lines = ["@HD\tVN:1.6\tSO:coordinate", *(f"@SQ\tSN:{name}\tLN:{len(bases)}" for name, bases in genome.items()),
             f"@RG\tID:{GROUP}\tPL:ONT\tPM:1A\tPU:PAA12345\tLB:hg001\tSM:hg001\tDS:basecall_model={MODEL} "
             f"modbase_models={MODEL}_5mC_5hmC@v2.0.1 runid={RUN}",
             "@PG\tID:samtools\tPN:samtools\tPP:basecaller\tVN:1.19.2\tCL:samtools sort -o calls.sorted.bam",
             "@CO\tAn invented file"]
    for number, read in enumerate(reads[:-1]):
        flag = (REVERSE if number % 2 else 0) | (DUPLICATE if number == 4 else 0)
        lines.append(record(read, flag, 101 + 10 * number, "500M", *aligner))
        if number == 6:
            lines.append(record(read, SECONDARY, 161, "500M", *aligner))
            lines.append(record(read, SUPPLEMENTARY | REVERSE, 161, "300H200M", *aligner, "SA:Z:chr1,161,+,500M,60,3;", cut=slice(300, None)))
    lines.append(record(reads[-1], UNMAPPED, 0, "*"))
    return "\n".join([*lines, ""])


if __name__ == "__main__":
    genome, reads = invent()
    (HERE / "genome.fa").write_text("".join(f">{name}\n{bases}\n" for name, bases in genome.items()))
    bam = subprocess.run([*sys.argv[1:], "view", "--bam", "--no-PG", "-"], input=alignment(genome, reads).encode(), stdout=subprocess.PIPE, check=True)
    (HERE / "calls.sorted.bam").write_bytes(bam.stdout)
