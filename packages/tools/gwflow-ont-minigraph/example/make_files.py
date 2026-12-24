"""Write the files of this example again: a tiny SV graph with known coordinates, and the reads of two runs.

    PYTHONPATH=tests python3 packages/tools/gwflow-ont-minigraph/example/make_files.py
"""

import random
from pathlib import Path

import synthetic_reads as synthetic

HERE = Path(__file__).resolve().parent
source = random.Random("tiny SV graph")


def bases(length):
    return "".join(source.choices("ACGT", k=length))


# Name, contig, start, and length of each segment. Rank 0 is the reference, and rank 1 comes from a made-up haplotype.
SEGMENTS = [("s1", "GRCh38#0#chr1", 0, 3000, 0), ("s2", "GRCh38#0#chr1", 3000, 3000, 0), ("s3", "GRCh38#0#chr1", 6000, 400, 0),
            ("s4", "GRCh38#0#chr1", 6400, 5600, 0), ("s5", "GRCh38#0#chr2", 0, 5000, 0), ("s6", "HAP#1#chr1", 3000, 600, 1)]
# The haplotype has 600 bases more after base 3000 of chr1, and lacks the 400 bases after base 6000.
LINKS = [("s1", "s2", 0), ("s2", "s3", 0), ("s3", "s4", 0), ("s1", "s6", 1), ("s6", "s2", 1), ("s2", "s4", 1)]

sequence = {name: bases(length) for name, _, _, length, _ in SEGMENTS}
lines = [f"S\t{name}\t{sequence[name]}\tLN:i:{length}\tSN:Z:{contig}\tSO:i:{start}\tSR:i:{rank}\n"
         for name, contig, start, length, rank in SEGMENTS]
lines += [f"L\t{first}\t+\t{second}\t+\t0M\tSR:i:{rank}\tL1:i:{len(sequence[first])}\tL2:i:{len(sequence[second])}\n"
          for first, second, rank in LINKS]
(HERE / "graph.gfa").write_text("".join(lines))

# The reference also has a contig that the graph lacks, as the decoys of the human reference.
(HERE / "genome.fa.fai").write_text("chr1\t12000\t6\t60\t61\nchr2\t5000\t12212\t60\t61\ndecoy\t1000\t17303\t60\t61\n")

insertion = sequence["s1"][2000:] + sequence["s6"] + sequence["s2"][:1000]
for run, sequences in (1, [sequence["s1"][500:2500], insertion]), (2, [sequence["s5"][1000:3000]]):
    group = synthetic.read_group(synthetic.run_id(f"example {run}"))
    reads = synthetic.make_reads(f"example {run}", len(sequences), group, sequences=sequences)
    (HERE / f"reads_{run}.bam").write_bytes(synthetic.ubam(reads, group))
