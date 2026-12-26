"""Write the synthetic genome, pangenome, and sample of this example again. Run it with the image of this package as its only argument.

    PYTHONPATH=tests .env/bin/python packages/tools/gwflow-ont-locityper/example/make_example.py IMAGE
"""

import sys
from pathlib import Path

import synthetic_graph as graph
import synthetic_panel as panel
from in_image import in_image

HERE = Path(__file__).resolve().parent
genome = panel.genome(30_000)
(HERE / "genome.fa").write_text(panel.fasta(genome))
in_image(sys.argv[1], HERE, """samtools faidx genome.fa
bgzip > pangenome.vcf.gz""", input=graph.vcf())
# The sample has the haplotypes A.1 and A.2 of the pangenome.
in_image(sys.argv[1], HERE, """minimap2 -ax lr:hq genome.fa - 2> /dev/null | samtools sort --no-PG -o alignment.bam -
samtools index alignment.bam""", input=panel.reads("S1", [("A", 1), ("A", 2)], genome, depth=8, length=3000))
