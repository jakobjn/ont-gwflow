"""Write the files of this example again: a small invented genome, and the alignment of a sample with one chrX and one chrY.

    PYTHONPATH=tests:scripts .env/bin/python packages/tools/gwflow-ont-deepvariant/example/make_files.py
"""

import json
import random
import tempfile
from pathlib import Path

from image import runtime_image
from in_image import alignment, in_image
from workspace import ROOT

HERE = Path(__file__).resolve().parent
CONTIGS = {"chr1": 4000, "chr2": 2000, "chrX": 4000, "chrY": 3000, "chrM": 600}
# The number of the 30 reads that have another base than the reference, by position.
VARIANTS = {("chr1", 1500): 15, ("chr1", 2500): 30, ("chrX", 500): 15, ("chrX", 1700): 6, ("chrX", 2500): 24, ("chrX", 3500): 15,
            ("chrY", 2000): 30, ("chrM", 300): 15}
OTHER_BASE = dict(zip("ACGT", "GTAC", strict=True))

source = random.Random("small variants")
genome = {name: "".join(source.choices("ACGT", k=length)) for name, length in CONTIGS.items()}
records = []
for contig, sequence in genome.items():
    for number in range(30):
        bases = list(sequence[10 * number:len(sequence) - 5 * number])
        for (name, position), changed in VARIANTS.items():
            if name == contig and number < changed:
                index = position - 1 - 10 * number
                bases[index] = OTHER_BASE[bases[index]]
        strand = 16 * (number % 2)
        records.append([f"{contig}_{number}", strand, contig, 10 * number + 1, 60, f"{len(bases)}M", "*", 0, 0, "".join(bases), "I" * len(bases)])

image = runtime_image(ROOT / "packages/tools/gwflow-ont-read-qc")
with tempfile.TemporaryDirectory() as work:
    for path in alignment(image, Path(work), records, list(CONTIGS.items())):
        (HERE / path.name.replace("a.bam", "alignment.bam")).write_bytes(path.read_bytes())
    (Path(work) / "genome.fa").write_text("".join(f">{name}\n{sequence}\n" for name, sequence in genome.items()))
    in_image(image, Path(work), "samtools faidx genome.fa")
    for name in ("genome.fa", "genome.fa.fai"):
        (HERE / name).write_bytes((Path(work) / name).read_bytes())
(HERE / "par.bed").write_text("chrX\t0\t1000\nchrY\t0\t1000\n")
(HERE / "karyotype.json").write_text(json.dumps({
    "schema_version": 1, "karyotype": "46,XY", "sex_chromosomes": "XY", "reason": None, "autosome_depth": 30.0, "chromosomes": []}, indent=2) + "\n")
