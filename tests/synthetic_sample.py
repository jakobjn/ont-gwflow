"""Invent a small genome with common variants, people, and their reads, to run the quality-control tools on. Nothing here is real."""

import random
from collections import Counter
from dataclasses import dataclass

import synthetic_reads

AUTOSOMES = [f"chr{number}" for number in range(1, 23)]
FEMALE = dict.fromkeys(AUTOSOMES, 2) | {"chrX": 2}
MALE = dict.fromkeys(AUTOSOMES, 2) | {"chrX": 1, "chrY": 1}


@dataclass(frozen=True)
class Variant:
    chromosome: str
    start: int  # From 0
    ref: str
    alt: str
    frequency: float


@dataclass(frozen=True)
class Genome:
    sequences: dict
    variants: list

    @classmethod
    def invent(cls, seed, length=3000, spacing=45, chromosomes=(*AUTOSOMES, "chrX", "chrY")):
        """Chromosomes of random bases, with a variant on every autosome at each multiple of `spacing`."""
        source = random.Random(f"genome {seed}")
        sequences = {name: "".join(source.choices("ACGT", k=length)) for name in chromosomes}
        variants = [Variant(name, start, ref := sequences[name][start], source.choice("ACGT".replace(ref, "")),
                            round(source.uniform(0.1, 0.5), 3))
                    for name in chromosomes if name in AUTOSOMES for start in range(spacing, length - 1, spacing)]
        return cls(sequences, variants)

    @property
    def lengths(self):
        return [(name, len(sequence)) for name, sequence in self.sequences.items()]

    def fasta(self):
        return "".join(f">{name}\n{sequence}\n" for name, sequence in self.sequences.items())

    def fai(self):
        lines, offset = [], 0
        for name, length in self.lengths:
            offset += len(name) + 2
            lines.append(f"{name}\t{length}\t{offset}\t{length}\t{length + 1}\n")
            offset += length + 1
        return "".join(lines)

    def panel(self):
        """The three files of a VerifyBamID2 panel by suffix. Its two principal components mean nothing here."""
        source = random.Random("panel")
        return {
            "UD": "".join(f"{source.gauss(0, 0.01):.6f}\t{source.gauss(0, 0.01):.6f}\n" for _ in self.variants),
            "mu": "".join(f"{v.chromosome}:{v.start + 1}_{v.ref}/{v.alt}\t{2 * v.frequency:.4f}\n" for v in self.variants),
            "bed": "".join(f"{v.chromosome}\t{v.start}\t{v.start + 1}\t{v.ref}\t{v.alt}\n" for v in self.variants),
        }

    def windows(self, start=1000, end=2000, step=500):
        """A BED file with windows in the middle of every chromosome, where the reads of a `Person` have an even depth."""
        return "".join(f"{name}\t{left}\t{left + step}\n" for name in self.sequences for left in range(start, end, step))

    def vcf(self, person=None, sample="PERSON"):
        """The variants with their allele frequency, or with the genotypes of a person."""
        header = ["##fileformat=VCFv4.2", '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">',
                  '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
                  *(f"##contig=<ID={name},length={length}>" for name, length in self.lengths),
                  "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", *(["FORMAT", sample] if person else [])])]
        rows = []
        for variant in self.variants:
            columns = [variant.chromosome, variant.start + 1, ".", variant.ref, variant.alt, ".", "PASS", f"AF={variant.frequency}"]
            if person:
                columns += ["GT", "/".join(str(int(copy[variant])) for copy in person.copies[variant.chromosome])]
            rows.append("\t".join(map(str, columns)))
        return "\n".join([*header, *rows, ""])


class Person:
    """The alleles of each copy of each chromosome."""

    def __init__(self, genome, seed, copies=FEMALE):
        """Invent an unrelated person with a number of copies of each chromosome."""
        source = random.Random(f"person {seed}")
        self.genome = genome
        self.copies = {name: [{variant: source.random() < variant.frequency for variant in genome.variants
                               if variant.chromosome == name} for _ in range(number)] for name, number in copies.items()}

    @classmethod
    def child(cls, seed, *parents, copies=FEMALE):
        """A person who gets each autosomal allele from one of the two copies of each parent. Variants are not linked."""
        source = random.Random(f"child {seed}")
        child = cls(parents[0].genome, seed, copies)
        for name in AUTOSOMES:
            child.copies[name] = [{variant: source.choice(parent.copies[name])[variant] for variant in parent.copies[name][0]}
                                  for parent in parents]
        return child

    def reads(self, depth=5, length=1000):
        """Error-free (chromosome, start, bases) tuples that cover the middle of each copy evenly to the given depth."""
        found = []
        for name, copies in self.copies.items():
            for alleles in copies:
                sequence = list(self.genome.sequences[name])
                for variant, present in alleles.items():
                    if present:
                        sequence[variant.start] = variant.alt
                step = length // depth
                found += [(name, start, "".join(sequence[start:start + length])) for start in range(0, len(sequence) - length + 1, step)]
        return found


def aligned(reads, name="read"):
    """The SAM records of error-free reads. See `in_image.sam`."""
    return [(f"{name}{number}", 0, chromosome, start + 1, 60, f"{len(bases)}M", "*", 0, 0, bases, "I" * len(bases))
            for number, (chromosome, start, bases) in enumerate(reads)]


def mixed(reads, foreign, fraction):
    """Replace a random fraction of the reads by the foreign reads from the same places. Both lists must have the same places."""
    source = random.Random("mix")
    replaced = set(source.sample(range(len(reads)), round(fraction * len(reads))))
    return [other if number in replaced else own for number, (own, other) in enumerate(zip(reads, foreign, strict=True))]


def delivery(reads, run="R1", laboratory_id="LAB-1"):
    """The filtered uBAM file of a run, and the read metrics that the intake Task retains for it."""
    group = synthetic_reads.read_group(synthetic_reads.run_id(run), sample=laboratory_id)
    records = synthetic_reads.make_reads(run, len(reads), group, sequences=[bases for _, _, bases in reads])
    lengths = Counter(len(bases) // 100 * 100 for _, _, bases in reads)
    bases = sum(len(bases) for _, _, bases in reads)
    kept = {
        "reads": len(reads), "bases": bases, "read_n50": 0, "median_read_quality": 0,  # Nothing reads these two
        "by_length": [{"from": length, "reads": count, "bases": count * length} for length, count in sorted(lengths.items())],
        "by_quality": [{"from": 14.5, "reads": len(reads), "bases": bases}] if reads else [],
    }
    metrics = {"schema_version": 1, "run_id": synthetic_reads.run_id(run), "min_read_quality": 9.0, "before_filter": kept, "after_filter": kept}
    return synthetic_reads.ubam([read | {"qualities": [30] * len(read["bases"])} for read in records], group), metrics
