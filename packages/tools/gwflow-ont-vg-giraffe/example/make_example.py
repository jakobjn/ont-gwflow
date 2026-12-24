"""Write the synthetic graph and reads of this example again. Run it with the image of this package as its only argument.

    PYTHONPATH=tests .env/bin/python packages/tools/gwflow-ont-vg-giraffe/example/make_example.py IMAGE
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import synthetic_graph as graph
import synthetic_reads as synthetic

HERE = Path(__file__).resolve().parent
# Two runs that together cover both haplotypes of sample A eight times, with reads of 3,000 bases.
LENGTH, STEP = 3000, 750

with tempfile.TemporaryDirectory() as directory:
    Path(directory, "graph.gfa").write_text(graph.gfa())
    command = ["apptainer", "--quiet", "exec", "--containall", "--bind", f"{directory}:/data", sys.argv[1],
               "micromamba", "run", "-p", "/opt/conda/envs/runtime", "vg", "gbwt", "-G", "/data/graph.gfa", "-g", "/data/graph.gbz"]
    subprocess.run(command, check=True)
    (HERE / "graph.gbz").write_bytes(Path(directory, "graph.gbz").read_bytes())
(HERE / "genome.fa.fai").write_text(graph.fasta_index())
for run in (1, 2):
    group = synthetic.read_group(synthetic.run_id(run))
    sequences = [bases[start:start + LENGTH] for contig in graph.VARIANTS
                 for bases in [graph.haplotype("A", run, contig)] for start in range(0, len(bases) - LENGTH + 1, STEP)]
    reads = synthetic.make_reads(run, len(sequences), group, sequences=sequences)
    (HERE / f"reads_{run}.bam").write_bytes(synthetic.ubam(reads, group))
