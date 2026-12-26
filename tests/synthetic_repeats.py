"""Invent repeats of a person, reads across them, and a catalogue in the format of STRchive. Nothing here is real.

gwflow-ont-repeats has these files in its example. Write them again with

    python3 tests/synthetic_repeats.py "$(./dev image gwflow-ont-minimap2 | tail -1)" packages/tools/gwflow-ont-repeats/example
"""

import json
import random
import shutil
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

from in_image import in_image
from synthetic_svs import reverse_complement, with_errors

FLANK, LENGTH = 8000, 5000  # Bases on each side of a repeat, and in a read
FILES = "genome.fa", "genome.fa.fai", "alignment.bam", "alignment.bam.bai", "catalogue.json"
VERSION = "STRchive v0.0.0"  # No such release exists.


@dataclass(frozen=True)
class Repeat:
    """The only repeat of a chromosome, and the copies that the person has of it. The reads have the haplotype of their copy.

    `ranges` holds the first and the last length of the benign, the intermediate, and the pathogenic range, or None.
    """

    chromosome: str
    copies: tuple[str, ...]
    motif: str = "CAG"
    units: int = 19
    pathogenic: tuple[str, ...] = ()  # The motif of the reference, unless given
    ranges: tuple = ((6, 26), (27, 35), (36, 250))
    reads: tuple[int, ...] = (10, 10)
    tagged: bool = True
    boundary: bool = False  # Two phase sets meet here, and the second one has the haplotypes the other way around.
    joined: int = 0  # Reads of the first copy that go on with something else behind the repeat, as two molecules in one read do.

    @property
    def region(self):
        return self.chromosome, FLANK, FLANK + self.units * len(self.motif)

    def entry(self, name):
        """What STRchive says about it, as far as anybody reads it. The real entries have more fields."""
        limits = {f"{kind}_{end}": value for kind, limits in zip(("benign", "intermediate", "pathogenic"), self.ranges)
                  for end, value in zip(("min", "max"), limits or (None, None))}
        return limits | {
            "id": name, "gene": name.split("_")[1], "disease": f"Invented disease of {name.split('_')[1]}", "evidence": ["Definitive"], "inheritance": ["AD"],
            "chrom": self.region[0], "start_hg38": self.region[1], "stop_hg38": self.region[2], "motif_len": len(self.motif),
            "reference_motif_reference_orientation": [self.motif], "pathogenic_motif_reference_orientation": list(self.pathogenic or [self.motif]),
            "benign_motif_reference_orientation": [], "unknown_motif_reference_orientation": []}


def flanks(repeat):
    source = random.Random(f"repeats {repeat.chromosome}")
    # The base before the repeat is none of its own, so the repeat begins where the catalogue says.
    return "".join(source.choices("ACGT", k=FLANK - 1)) + "T", "T" + "".join(source.choices("ACGT", k=FLANK - 1))


def fastq(repeats, rate=0.01):
    """Reads at even distances. Each one reaches the repeat, and crosses it if the copy is not longer than the read."""
    for repeat in repeats.values():
        before, after = flanks(repeat)
        errors = random.Random(f"reads {repeat.chromosome}")
        for number, (allele, count) in enumerate(zip(repeat.copies, repeat.reads), 1):
            sequence = before + allele + after
            first, last = FLANK - LENGTH + 500, FLANK + len(allele) - 500
            for index in range(count):
                start = max(0, first + (last - first) * (2 * index + 1) // (2 * count))
                bases = with_errors(sequence[start:start + LENGTH], rate, errors)
                turned = repeat.boundary and index >= count // 2
                haplotype, block = 3 - number if turned else number, 9000 if turned else 100
                tags = f"HP:i:{haplotype}\tPS:i:{block}" if repeat.tagged else ""
                if number == 1 and index < repeat.joined:
                    kept = FLANK + len(allele) + 40 - start
                    bases = bases[:kept] + "".join(errors.choices("ACGT", k=1500))
                yield f"@{repeat.chromosome}.{number}.{index}\t{tags}\n{reverse_complement(bases) if index % 2 else bases}\n+\n{'5' * len(bases)}\n"


def write_files(image, directory, repeats, sample="S1"):
    """Write the reference, the reads as the pipeline aligns them, and the catalogue."""
    # The published genome has its repeats in lowercase letters.
    genome = {repeat.chromosome: (repeat.motif.replace("N", "A") * repeat.units).lower() for repeat in repeats.values()}
    for repeat in repeats.values():
        genome[repeat.chromosome] = genome[repeat.chromosome].join(flanks(repeat))
    (directory / "genome.fa").write_text("".join(f">{name}\n{sequence}\n" for name, sequence in genome.items()))
    (directory / "reads.fastq").write_text("".join(fastq(repeats)))
    in_image(image, directory, f"""samtools faidx genome.fa
minimap2 -a -y -x lr:hq -t 2 -R '@RG\\tID:R1\\tSM:{sample}' -Y --secondary=no genome.fa reads.fastq 2> minimap2.log |
    samtools sort --no-PG --write-index -o alignment.bam##idx##alignment.bam.bai -""")
    (directory / "catalogue.json").write_text(json.dumps([repeat.entry(name) for name, repeat in repeats.items()], indent=1) + "\n")
    return {name: directory / name for name in FILES}


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=Path.home() / ".cache/ont-gwflow") as work:
        example = {"ONE_GENE1": Repeat("chr4", ("CAG" * 17, "CAG" * 42)), "TWO_GENE2": Repeat("chr9", ("CAG" * 17, "CAG" * 22)),
                   "THREE_GENE3": Repeat("chr12", ("CAG" * 17, "CAG" * 2500))}
        for path in write_files(Path(sys.argv[1]), Path(work), example).values():
            shutil.copy(path, sys.argv[2])
