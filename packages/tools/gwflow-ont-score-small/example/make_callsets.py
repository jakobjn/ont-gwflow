"""Write the example's inputs again: an invented genome, its truth set, and a callset with one case of each kind.

Usage: make_callsets.py BASH..., where the arguments are a command that runs Bash with bcftools.
The cases are far apart, so none changes the score of another.
"""

import random
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPEAT = 3000
OPEN = 11000, 11200, 11400  # GRCh38 has a few bases that are neither known nor N, such as the B at chr3:16,902,883. longcallD writes N there.
REGIONS = "chr1\t0\t25000\nchrX\t0\t9000\nchrY\t0\t5000\n"
STRATA = {"edge.bed": "# chr1:4001-5000\nchr1\t4000\t5000\tname\n", "nothing.bed": "chr1\t24000\t24100\n", "outside.bed": "chr1\t26000\t28000\n"}


def invent():
    """Three chromosomes without equal neighbours, so that a variant can be written in one way only, except in the repeat of CA."""
    source, genome = random.Random("score example"), {}
    for name, length in (("chr1", 30000), ("chrX", 10000), ("chrY", 6000)):
        bases = [""]
        while len(bases) <= length:
            bases.append(source.choice([base for base in "ACGT" if base != bases[-1]]))
        genome[name] = "".join(bases)
    chr1 = genome["chr1"]
    chr1 = f"{chr1[:REPEAT - 1]}G{'CA' * 10}T{chr1[REPEAT + 21:]}"
    for position in OPEN:
        chr1 = f"{chr1[:position - 1]}B{chr1[position:]}"
    genome["chr1"] = chr1
    return genome


GENOME = invent()
NEXT, OTHER = dict(zip("ACGT", "CGTA")), dict(zip("ACGT", "GTAC"))


def base(position, chromosome="chr1"):
    return GENOME[chromosome][position - 1]


def record(position, ref, alt, genotype, filter="PASS", chromosome="chr1", phase_set=None):
    keys, values = ("GT", genotype) if phase_set is None else ("GT:PS", f"{genotype}:{phase_set}")
    return chromosome, position, ref, alt, filter, keys, values


def snp(position, genotype, filter="PASS", chromosome="chr1", **options):
    ref = base(position, chromosome)
    return record(position, ref, NEXT[ref], genotype, filter, chromosome, **options)


def two_alleles(position, genotype):
    ref = base(position)
    return record(position, ref, f"{NEXT[ref]},{OTHER[ref]}", genotype)


def deletion(position, length, genotype):
    return record(position, GENOME["chr1"][position - 1:position + length], base(position), genotype)


def insertion(position, bases, genotype):
    return record(position, base(position), base(position) + bases, genotype)


def as_n(records):
    return [(chromosome, position, ref.replace("B", "N"), alt.replace("B", "N"), *others) for chromosome, position, ref, alt, *others in records]


def under_deletion(position, genotype):
    """A variant on one copy, where the other copy has no base because of a deletion."""
    return record(position, base(position), f"{NEXT[base(position)]},*", genotype)


# The truth and the calls of every case.
CASES = {
    "the same variant": ([snp(1000, "0|1")], [snp(1000, "0/1")]),
    "a different representation": ([deletion(REPEAT, 2, "0|1")], [deletion(REPEAT + 18, 2, "0/1")]),
    "one copy called as two": ([snp(1200, "0|1")], [snp(1200, "1/1")]),
    "two copies called as one": ([snp(1400, "1|1")], [snp(1400, "0/1")]),
    "missed": ([snp(1600, "0|1")], []),
    "false": ([], [snp(1800, "0/1")]),
    "false outside the confident regions": ([], [snp(27000, "0/1")]),
    "the last base of the stratum": ([snp(5000, "0|1")], [snp(5000, "0/1")]),
    "the first base after the stratum": ([snp(5001, "0|1")], [snp(5001, "0/1")]),
    "RefCall": ([snp(6000, "0|1")], [snp(6000, "0/0", "RefCall")]),
    "not PASS": ([snp(6200, "0|1")], [snp(6200, "0/1", "LowQual")]),
    "half missing": ([snp(6400, "0|1")], [snp(6400, "./1")]),
    "haploid chrX": ([snp(1000, "1", chromosome="chrX")], [snp(1000, "1", chromosome="chrX")]),
    "haploid chrX, called as two equal copies": ([snp(2000, "1", chromosome="chrX")], [snp(2000, "1/1", chromosome="chrX")]),
    "haploid chrX, called as heterozygous": ([snp(3000, "1", chromosome="chrX")], [snp(3000, "0/1", chromosome="chrX")]),
    "false on chrY, where the truth has no variant": ([], [snp(1000, "1", chromosome="chrY")]),
    "a variant under a deletion": ([deletion(7000, 10, "1|0"), under_deletion(7005, "2|1")], [deletion(7000, 10, "0/1"), under_deletion(7005, "1/2")]),
    "two different alleles": ([two_alleles(7400, "1|2")], [two_alleles(7400, "1/2")]),
    "two different alleles in two records, as in a merged callset": (
        [record(10600, GENOME["chr1"][10599:10602], f"{base(10600)},{base(10600)}TT{GENOME['chr1'][10600:10602]}", "1|2")],
        [deletion(10600, 2, "./1"), insertion(10600, "TT", "./1")]),
    "one of two different alleles": ([two_alleles(7800, "1|2")], [snp(7800, "0/1")]),
    "close variants on two copies, called without a phase": ([snp(8000, "1|0"), snp(8003, "0|1")], [snp(8000, "0/1"), snp(8003, "0/1")]),
    "close variants on two copies, called on one": (
        [snp(8400, "1|0"), snp(8403, "0|1")], [snp(8400, "0|1", phase_set=8400), snp(8403, "0|1", phase_set=8400)]),
    "an insertion of 49 bases": ([insertion(9000, "ACGTGCT" * 7, "0|1")], [insertion(9000, "ACGTGCT" * 7, "0/1")]),
    "an insertion of 50 bases, missed": ([insertion(9500, "ACGTG" * 10, "0|1")], []),
    "a deletion of 50 bases, false": ([], [deletion(10000, 50, "0/1")]),
    "a deletion over an open base": ([deletion(OPEN[0] - 3, 6, "0|1")], as_n([deletion(OPEN[0] - 3, 6, "0/1")])),
    "an insertion after an open base": ([insertion(OPEN[1], "ACG", "0|1")], as_n([insertion(OPEN[1], "ACG", "0/1")])),
    "a deletion after an open base, which is false": ([], as_n([deletion(OPEN[2], 3, "0/1")])),
}


def vcf(records):
    order = list(GENOME)
    records = sorted(records, key=lambda record: (order.index(record[0]), record[1]))
    return "\n".join([
        "##fileformat=VCFv4.2", *(f'##FILTER=<ID={name},Description="{name}">' for name in ("RefCall", "LowQual", "check")),
        *(f"##contig=<ID={name},length={len(bases)}>" for name, bases in GENOME.items()),
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS",
        *(f"{chromosome}\t{position}\t.\t{ref}\t{alt}\t30\t{passed}\t.\t{keys}\t{values}"
          for chromosome, position, ref, alt, passed, keys, values in records), ""])


def callsets(cases=CASES.values()):
    truth, calls = zip(*cases)
    return {"truth": vcf(sum(truth, [])), "calls": vcf(sum(calls, []))}


if __name__ == "__main__":
    (HERE / "genome.fa").write_text("".join(f">{name}\n{bases}\n" for name, bases in GENOME.items()))
    (HERE / "regions.bed").write_text(REGIONS)
    for name, text in STRATA.items():
        (HERE / name).write_text(text)
    offset, index = 0, []
    for name, bases in GENOME.items():
        offset += len(name) + 2
        index.append(f"{name}\t{len(bases)}\t{offset}\t{len(bases)}\t{len(bases) + 1}\n")
        offset += len(bases) + 1
    (HERE / "genome.fa.fai").write_text("".join(index))
    for name, text in callsets().items():
        subprocess.run([*sys.argv[1:], "-c", f"bcftools view --no-version -Oz --write-index=tbi -o {name}.vcf.gz -"], cwd=HERE, input=text, text=True, check=True)
