"""Write the files of this example again: a small invented genome, and the alignment of a man. Nothing here is real.

    PYTHONPATH=tests:scripts .env/bin/python packages/composites/gwflow-ont-gated-calls/example/make_files.py
"""

import json
import tempfile
from pathlib import Path

from image import runtime_image
from in_image import alignment
from synthetic_sample import Genome, Person, aligned
from workspace import ROOT

HERE = Path(__file__).resolve().parent
genome = Genome.invent(5, length=30000, spacing=150, chromosomes=("chr1", "chr2", "chrX", "chrY"), varied=("chr1", "chr2", "chrX"))
man = Person(genome, "man", {"chr1": 2, "chr2": 2, "chrX": 1, "chrY": 1})
with tempfile.TemporaryDirectory() as work:
    paths = alignment(runtime_image(ROOT / "packages/tools/gwflow-ont-read-qc"), Path(work), aligned(man.reads(depth=8, length=8000)), genome.lengths)
    for path in paths:
        (HERE / path.name.replace("a.bam", "alignment.bam")).write_bytes(path.read_bytes())
for name, text in {"genome.fa": genome.fasta(), "genome.fa.fai": genome.fai(), "graph.gfa": genome.graph(), "repeats.bed": "chr1\t5000\t5100\n",
                   "par.bed": "chrX\t0\t1000\nchrY\t0\t1000\n"}.items():
    (HERE / name).write_text(text)
(HERE / "karyotype.json").write_text(json.dumps({
    "schema_version": 1, "karyotype": "46,XY", "sex_chromosomes": "XY", "reason": None, "autosome_depth": 16.0, "chromosomes": []}, indent=2) + "\n")
