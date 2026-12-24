"""Write the synthetic reads of this example again. They are pieces of genome.fa, two for each run.

    PYTHONPATH=tests python3 packages/tools/gwflow-ont-minimap2/example/make_reads.py
"""

from pathlib import Path

import synthetic_reads as synthetic

HERE = Path(__file__).resolve().parent
chr1, chr2 = ("".join(contig.split("\n")[1:]) for contig in (HERE / "genome.fa").read_text().split(">")[1:])

for run, sequences in (1, [chr1[100:600], chr2[50:500]]), (2, [chr1[300:800], chr2[100:600]]):
    group = synthetic.read_group(synthetic.run_id(f"example {run}"))
    reads = synthetic.make_reads(f"example {run}", 2, group, sequences=sequences)
    (HERE / f"reads_{run}.bam").write_bytes(synthetic.ubam(reads, group))
