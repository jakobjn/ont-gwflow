"""Invent reads with methylation in regions that a parent decides, and a list of these regions in the format of PatMat. Nothing here is real.

gwflow-ont-modkit has the first two chromosomes in its example. Write them again with

    python3 tests/synthetic_methylation.py "$(./dev image gwflow-ont-longphase | tail -1)" packages/tools/gwflow-ont-modkit/example
"""

import random
import shutil
import sys
import tempfile
from pathlib import Path

from synthetic_haplotypes import Copy, reads, write_alignment

REGION = 8000, 12000  # In each chromosome
BOUNDARY = 10000  # Two phase sets meet here on chr15.
GENOME = {name: "".join(random.Random(f"methylation {name}").choices("ACGT", k=20000)) for name in ("chr11", "chr15", "chr20", "chr21", "chr4", "chrX")}
FILES = "genome.fa", "genome.fa.fai", "alignment.bam", "alignment.bam.bai", "regions.tsv"


def tagged(records, haplotype, phase_set):
    return [[*record, f"HP:i:{haplotype}", f"PS:i:{phase_set}"] for record in records]


def invent():
    """The reads of each chromosome, 5000 bases long. One copy is methylated, and the region of the other one is not."""
    found = {}
    copies = {name: (Copy(sequence, []), Copy(sequence, [], [REGION])) for name, sequence in GENOME.items()}

    methylated, other = copies["chr11"]
    found["chr11"] = tagged(reads("11m", methylated, 5000, 600), 1, 100) + tagged(reads("11u", other, 5000, 700), 2, 100)
    # The first haplotype of the second phase set is the other copy.
    methylated, other = copies["chr15"]
    found["chr15"] = [record for name, copy, haplotype in (("15m", methylated, 1), ("15u", other, 2))
                      for record in tagged(reads(f"{name}L", copy, 5000, 600, end=BOUNDARY), haplotype, 100)
                      + tagged(reads(f"{name}R", copy, 5000, 600, start=BOUNDARY), 3 - haplotype, BOUNDARY)]
    # Only one copy has reads with a haplotype.
    methylated, other = copies["chr20"]
    found["chr20"] = tagged(reads("20m", methylated, 5000, 600), 1, 100) + reads("20u", other, 5000, 600)
    found["chr21"] = [record for number in range(3) for record in reads(f"21{number}", copies["chr21"][number % 2], 5000, 900)]
    found["chrX"] = reads("X", copies["chrX"][1], 5000, 600)
    return found  # chr4 has no reads.


def with_doubt(records):
    """The same reads with probabilities that differ from call to call. modkit leaves out the least certain calls, which would be all of one kind if they were equal."""
    source = random.Random("doubt")
    for record in records:
        for index, field in enumerate(record):
            if str(field).startswith("ML:B:C,"):
                chances = [int(chance) for chance in field.split(",")[1:]]
                record[index] = "ML:B:C" + "".join(f",{source.randint(1, 20) if chance == 3 else source.randint(228, chance) if chance == 250 else chance}" for chance in chances)
    return records


def write_files(image, directory, chromosomes=tuple(GENOME), change=lambda records: records):
    """`change` gets the reads of a chromosome, and returns those to write."""
    records = {name: change(with_doubt(found)) for name, found in invent().items() if name in chromosomes}
    write_alignment(image, directory, {name: GENOME[name] for name in chromosomes}, records)
    rows = [("Chromosome", "Start", "End", "Methylated_allele", "Name", "Reference")]
    rows += [(name, *REGION, "Maternal", f"GENE{name[3:]},REGION_{name[3:]}", "Ada,Ben,Cy") for name in chromosomes]
    # Only two different studies found this one.
    rows.append((chromosomes[0], 2000, 3000, "Paternal", "OTHER", "Ada,Ben,Ada"))
    (directory / "regions.tsv").write_text("".join("\t".join(map(str, row)) + "\n" for row in rows))
    return {name: directory / name for name in FILES}


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=Path.home() / ".cache/ont-gwflow") as work:
        for path in write_files(Path(sys.argv[1]), Path(work), ("chr11", "chr20")).values():
            shutil.copy(path, sys.argv[2])
