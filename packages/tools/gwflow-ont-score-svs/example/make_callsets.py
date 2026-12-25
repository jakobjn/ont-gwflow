"""Write the example's inputs again: an invented genome, its truth set, and callsets with one case of each kind.

Usage: make_callsets.py BASH..., where the arguments are a command that runs Bash with bcftools.
The cases are more than 5 kb apart, so none changes the score of another.
"""

import json
import random
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
UNIT = "ACGGTCATTGCAAGTCCTAGATTCGCTTAACCGTGATCTGGACATTCAGGCTATCGTTAG"  # 60 bases
REPEAT = 61000  # A tandem repeat of six units starts after this base of chr1.
OPEN = 91150  # GRCh38 has a few bases that are neither known nor N, such as the B at chr3:16,902,883.
OPEN_IN_REPEAT = 97200
LENGTHS = {"chr1": 180000, "chr2": 10000, "chr3": 120000, "chrX": 30000}
REGIONS = "chr1\t0\t30000\nchr1\t36000\t150000\nchr2\t0\t10000\nchr3\t0\t100000\nchrX\t0\t30000\n"
STRATA = {
    "repeats.bed": f"#chrom\tstart\tend\nchr1\t{REPEAT}\t{REPEAT + 360}\tname\nchr1\t{OPEN_IN_REPEAT - 200}\t{OPEN_IN_REPEAT + 400}\n",
    # Half of the first deletion, and one base less than half of the second one. The insertion is between the last base and the next one.
    "edge.bed": "chr1\t1150\t2000\nchr1\t7151\t8000\nchr1\t12000\t13000\n",
    "nothing.bed": "chr1\t24500\t24600\n",
}


def invent():
    source, genome = random.Random("structural example"), {}
    for name, length in LENGTHS.items():
        genome[name] = "".join(source.choices("ACGT", k=length))
    chr1 = genome["chr1"]
    for start in (REPEAT, OPEN_IN_REPEAT - 200):
        chr1 = chr1[:start] + UNIT * 6 + chr1[start + 360:]
    for position in (OPEN, OPEN_IN_REPEAT):
        chr1 = chr1[:position - 1] + "B" + chr1[position:]
    return genome | {"chr1": chr1}


GENOME = invent()


def novel(name, length):
    """Bases that are nowhere in the genome. The same name gives the same bases."""
    return "".join(random.Random(name).choices("ACGT", k=length))


def bases(position, length=1, chromosome="chr1"):
    """The bases from a position, which counts from 1."""
    return GENOME[chromosome][position - 1:position - 1 + length]


def record(position, ref, alt, genotype, info=".", filter="PASS", chromosome="chr1"):
    return chromosome, position, ref, alt, filter, info, genotype


def deletion(position, length, genotype, chromosome="chr1", **options):
    return record(position, bases(position, length + 1, chromosome), bases(position, 1, chromosome), genotype, chromosome=chromosome, **options)


def insertion(position, inserted, genotype, chromosome="chr1", **options):
    return record(position, bases(position, 1, chromosome), bases(position, 1, chromosome) + inserted, genotype, chromosome=chromosome, **options)


def symbolic(kind, position, length, genotype, chromosome="chr1", **options):
    """A call that names its type and place, but not its bases."""
    return record(position, bases(position, 1, chromosome), f"<{kind}>", genotype, f"SVTYPE={kind};SVLEN={length};END={position + length}", chromosome=chromosome, **options)


def without_bases(position, length, genotype):
    return record(position, bases(position), "<INS>", genotype, f"SVTYPE=INS;END={position}" + (f";SVLEN={length}" if length else ""))


# The truth and the calls of every case. Truvari compares these.
CASES = {
    "the same deletion": ([deletion(1000, 300, "0|1")], [deletion(1000, 300, "0/1")]),
    "a deletion with other ends": ([deletion(7000, 300, "0|1")], [deletion(7010, 280, "0/1")]),
    "the same insertion on both copies": ([insertion(13000, novel("a", 200), "1|1")], [insertion(13000, novel("a", 200), "1/1")]),
    "missed": ([deletion(19000, 1500, "0|1")], []),
    "false": ([], [deletion(25000, 120, "0/1")]),
    "a false deletion over a gap in the confident regions": ([], [deletion(29000, 15000, "0/1")]),
    "false outside the confident regions": ([], [insertion(160000, novel("b", 90), "0/1")]),
    "another sequence at the same place": ([insertion(49000, novel("c", 100), "0|1")], [insertion(49000, novel("d", 100), "0/1")]),
    "an insertion written in another way": (
        [insertion(REPEAT, UNIT, "0|1"), insertion(REPEAT + 240, UNIT, "0|1")], [insertion(REPEAT + 60, UNIT * 2, "0/1")]),
    "one copy called as two": ([deletion(67000, 80, "0|1")], [deletion(67000, 80, "1/1")]),
    "called with the genotype of the reference": ([deletion(73000, 80, "0|1")], [deletion(73000, 80, "0/0")]),
    "called without a genotype": ([deletion(79000, 80, "1|1")], [deletion(79000, 80, "./.")]),
    "filtered by its caller": ([deletion(85000, 80, "0|1")], [deletion(85000, 80, "0/1", filter="q5")]),
    "a deletion with an open base": (
        [deletion(OPEN - 150, 300, "0|1")], [record(OPEN - 150, bases(OPEN - 150, 301).replace("B", "N"), bases(OPEN - 150), "0/1")]),
    "an insertion written in another way, near an open base": (
        [insertion(OPEN_IN_REPEAT - 200, UNIT, "0|1"), insertion(OPEN_IN_REPEAT + 40, UNIT, "0|1")], [insertion(OPEN_IN_REPEAT - 140, UNIT * 2, "0/1")]),
    "a deletion without its bases": ([deletion(103000, 2000, "0|1")], [symbolic("DEL", 103000, 2000, "0/1")]),
    "a duplication": ([insertion(110000, bases(110001, 600), "0|1")], [symbolic("DUP", 110000, 600, "0/1")]),
    "an insertion without its bases": ([insertion(116000, novel("e", 100), "0|1")], [without_bases(116000, 100, "0/1")]),
    "an insertion without a length": ([insertion(122000, novel("f", 100), "0|1")], [without_bases(122000, None, "0/1")]),
    "types without a truth": ([], [symbolic("INV", 128000, 500, "0/1"), record(129000, bases(129000), f"{bases(129000)}]chr2:500]", "0/1", "SVTYPE=BND")]),
    "a true insertion shorter than the limit": ([insertion(134000, novel("g", 45), "0|1")], [insertion(134000, novel("g", 45) + "ACGTACG", "0/1")]),
    "two alleles in one record": (
        [record(140000, bases(140000), f"{bases(140000)}{novel('h', 70)},{bases(140000)}{novel('i', 150)}", "1|2")],
        [record(140000, bases(140000), f"{bases(140000)}{novel('h', 70)},{bases(140000)}{novel('i', 150)}", "1/2")]),
    "two almost equal alleles called as one": (
        [insertion(146000, novel("j", 200), "1|0"), insertion(146000, novel("j", 200) + "ACG", "0|1")], [insertion(146000, novel("j", 200), "1/1")]),
    "false where the truth has no variant": ([], [insertion(5000, novel("k", 60), "0/1", "chr2")]),
    "called twice": ([deletion(7000, 100, "0|1", "chr3")], [deletion(7000, 100, "0/1", "chr3"), deletion(7005, 100, "0/1", "chr3")]),
    "haploid chrX": ([deletion(5000, 100, "1", "chrX")], [deletion(5000, 100, "1/1", "chrX")]),
    "haploid chrX, called as heterozygous": ([deletion(12000, 100, "1", "chrX")], [deletion(12000, 100, "0/1", "chrX")]),
    "a true deletion over the edge of a confident region": ([deletion(149900, 150, "0|1")], [deletion(149900, 150, "0/1")]),
}

# The truth and the calls of every case of the scorer that compares only which bases have another number of copies. A call has a type, a start and an end
# that count from 0, the copies that its caller estimates, and a chromosome. chrX has one copy, and no caller judged chr2.
LARGE_CASES = {
    "a deletion with other ends": ([deletion(5000, 5000, "0|1", "chr3")], [("DEL", 5200, 10300, 1.1, "chr3")]),
    "a deletion found in two parts": ([deletion(15000, 10000, "1|1", "chr3")], [("DEL", 15000, 18000, 0.2, "chr3"), ("DEL", 19000, 25000, 0, "chr3")]),
    "a deletion called far too long": ([deletion(30000, 3000, "0|1", "chr3")], [("DEL", 28000, 36000, 1, "chr3")]),
    "a duplication": ([insertion(40000, bases(40001, 4000, "chr3"), "0|1", "chr3")], [("DUP", 39800, 44100, 3, "chr3")]),
    "a duplication written after its copy": ([insertion(54000, bases(50001, 4000, "chr3"), "0|1", "chr3")], [("DUP", 50000, 54000, 4, "chr3")]),
    "an insertion of new bases, called as a duplication": ([insertion(60000, novel("l", 4000), "0|1", "chr3")], [("DUP", 58000, 62000, 3, "chr3")]),
    "a deletion called as a duplication": ([deletion(66000, 4000, "0|1", "chr3")], [("DUP", 66000, 70000, 3, "chr3")]),
    "a true deletion shorter than the limit": ([deletion(75000, 1800, "0|1", "chr3")], [("DEL", 74900, 77000, 1, "chr3")]),
    "missed": ([deletion(80000, 3000, "0|1", "chr3")], []),
    "two equal alleles in two records": ([deletion(86000, 3000, "1|0", "chr3"), deletion(86000, 3000, "0|1", "chr3")], [("DEL", 86000, 89000, 0, "chr3")]),
    "false, mostly in a confident region": ([], [("DEL", 97000, 102000, 1, "chr3")]),
    "false, mostly outside": ([], [("DEL", 105000, 110000, 1, "chr3")]),
    "haploid chrX": ([deletion(5000, 4000, "1", "chrX")], [("DEL", 5000, 9000, 0, "chrX")]),
    "haploid chrX, with a copy left": ([deletion(12000, 4000, "1", "chrX")], [("DEL", 12000, 16000, 0.8, "chrX")]),
    "without a number of copies": ([deletion(20000, 4000, "1", "chrX")], [("DEL", 20000, 24000, None, "chrX")]),
    "on a chromosome that was not judged": ([deletion(3000, 3000, "0|1", "chr2")], []),
}
COPIES = {"chr3": 2, "chrX": 1}


def cnv_callset(calls, caller="qdnaseq"):
    """The document of the read-depth callers. The second caller has one false call of its own."""
    spans = [(caller, *call) for call in calls] + [("cnvpytor", "DUP", 26000, 28000, 3, "chrX")]
    return {
        "schema_version": 1, "error_mode": "read_depth", "not_assessed": [{"caller": "spectre", "reason": "Not used"}],
        "regions": [{"caller": name, "chromosome": chromosome, "start": 0, "end": length, "expected_copies": COPIES.get(chromosome),
                     "reason": None if chromosome in COPIES else "Not judged"}
                    for name in (caller, "cnvpytor") for chromosome, length in LENGTHS.items()],
        "cnvs": [{"id": f"{chromosome}_{start}_{kind}", "chromosome": chromosome, "start": start, "end": end, "type": kind, "callers": [name],
                  "calls": [{"caller": name, "start": start, "end": end, "copies": copies}]}
                 for name, kind, start, end, copies, chromosome in spans]}


def large_callsets(cases=LARGE_CASES.values()):
    """The truth, and the calls twice: as the document of the read-depth callers, and as a VCF with genotypes that say the same."""
    truth, calls = (sum(side, []) for side in zip(*cases))
    records = [symbolic(kind, start, end - start, "./." if copies is None else GENOTYPES[COPIES[chromosome], kind, round(copies)], chromosome)
               for kind, start, end, copies, chromosome in calls]
    return {"large_truth": vcf(truth), "large_calls": vcf(records), "cnvs": cnv_callset(calls)}


# By the expected copies, the type, and the copies.
GENOTYPES = {(2, "DEL", 1): "0/1", (2, "DEL", 0): "1/1", (2, "DUP", 3): "0/1", (2, "DUP", 4): "1/1", (1, "DEL", 0): "1", (1, "DEL", 1): "0"}


def vcf(records):
    order = list(GENOME)
    records = sorted(records, key=lambda record: (order.index(record[0]), record[1]))
    return "\n".join([
        "##fileformat=VCFv4.2", '##FILTER=<ID=q5,Description="Low quality">', '##FILTER=<ID=check,Description="A person must look at it">',
        *(f"##contig=<ID={name},length={len(sequence)}>" for name, sequence in GENOME.items()),
        *(f'##INFO=<ID={name},Number={number},Type={kind},Description="{name}">' for name, number, kind in (
            ("SVTYPE", 1, "String"), ("SVLEN", 1, "Integer"), ("END", 1, "Integer"), ("ERROR_MODES", ".", "String"), ("CALLERS", ".", "String"))),
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS",
        *(f"{chromosome}\t{position}\t.\t{ref}\t{alt}\t30\t{passed}\t{info}\tGT\t{genotype}"
          for chromosome, position, ref, alt, passed, info, genotype in records), ""])


def callsets(cases=CASES.values()):
    truth, calls = zip(*cases)
    return {"truth": vcf(sum(truth, [])), "calls": vcf(sum(calls, []))}


def reference(genome=GENOME):
    """The FASTA file of a genome and its index."""
    offset, index = 0, []
    for name, sequence in genome.items():
        offset += len(name) + 2
        index.append(f"{name}\t{len(sequence)}\t{offset}\t{len(sequence)}\t{len(sequence) + 1}\n")
        offset += len(sequence) + 1
    return {"genome.fa": "".join(f">{name}\n{sequence}\n" for name, sequence in genome.items()), "genome.fa.fai": "".join(index)}


if __name__ == "__main__":
    for name, text in {**reference(), "regions.bed": REGIONS, **STRATA}.items():
        (HERE / name).write_text(text)
    large = large_callsets()
    (HERE / "cnvs.json").write_text(json.dumps(large.pop("cnvs"), indent=1) + "\n")
    for name, text in (callsets() | large).items():
        subprocess.run([*sys.argv[1:], "-c", f"bcftools view --no-version -Oz --write-index=tbi -o {name}.vcf.gz -"], cwd=HERE, input=text, text=True, check=True)
