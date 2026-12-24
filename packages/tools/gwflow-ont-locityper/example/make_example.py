"""Write the synthetic genome and pangenome of this example again. Run it with the image of this package as its only argument.

    PYTHONPATH=tests .env/bin/python packages/tools/gwflow-ont-locityper/example/make_example.py IMAGE
"""

import subprocess
import sys
from pathlib import Path

import synthetic_graph as graph

HERE = Path(__file__).resolve().parent
(HERE / "genome.fa").write_text(graph.fasta())
(HERE / "genome.fa.fai").write_text(graph.fasta_index())
command = ["apptainer", "--quiet", "exec", "--containall", sys.argv[1], "micromamba", "run", "-p", "/opt/conda/envs/runtime", "bgzip"]
(HERE / "pangenome.vcf.gz").write_bytes(subprocess.run(command, input=graph.vcf().encode(), check=True, capture_output=True).stdout)
