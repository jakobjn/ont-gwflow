"""Invent the two copies of each chromosome of a man, reads of each copy with their exact alignment, and his callset. Nothing here is real.

gwflow-ont-longphase has these files in its example. Write them again with

    PYTHONPATH=tests python3 tests/synthetic_haplotypes.py "$(./dev image gwflow-ont-longphase | tail -1)" DIRECTORY
"""

import gzip
import json
import random
import shutil
import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

from in_image import in_image

METHYLATED, UNMETHYLATED = 250, 3  # Of the 256 steps of a probability


@dataclass(frozen=True)
class Change:
    """A variant on one copy or on both, with a base before an insertion or a deletion. `start` counts from 0."""

    start: int
    ref: str
    alt: str

    @property
    def end(self):
        return self.start + len(self.ref)


@dataclass
class Copy:
    """One copy of a chromosome. Each C of a CpG is methylated, except in the regions `unmethylated`."""

    sequence: str
    changes: list
    unmethylated: list = field(default_factory=list)

    def read(self, start, end):
        """The bases of the reference from start to end as this copy has them, as (start, CIGAR, bases, reference position of each base)."""
        bases, cigar, places, position = [], [], [], start
        for change in sorted(self.changes, key=lambda change: change.start):
            if change.start < position or change.end >= end:
                continue
            bases += [self.sequence[position:change.start], change.alt]
            places += [*range(position, change.start + 1), *[None] * (len(change.alt) - 1)]
            matched = change.start - position + 1
            cigar += [(matched, "M"), (len(change.alt) - 1, "I"), (len(change.ref) - 1, "D")]
            position = change.end
        bases.append(self.sequence[position:end])
        places += range(position, end)
        cigar.append((end - position, "M"))
        joined = []
        for length, letter in cigar:
            if length and joined and joined[-1][1] == letter:
                joined[-1] = joined[-1][0] + length, letter
            elif length:
                joined.append((length, letter))
        return start, "".join(f"{length}{letter}" for length, letter in joined), "".join(bases), places

    def is_methylated(self, position):
        return not any(start <= position < end for start, end in self.unmethylated)


def invent(seed, length):
    return "".join(random.Random(f"haplotypes {seed}").choices("ACGT", k=length))


def snv(sequence, start):
    return Change(start, sequence[start], "ACGT"[("ACGT".index(sequence[start]) + 1) % 4])


def deletion(sequence, start, length):
    return Change(start, sequence[start:start + length + 1], sequence[start])


def insertion(sequence, start, bases):
    return Change(start, sequence[start], sequence[start] + bases)


def reads(name, copy, length, step, offset=0, start=0, end=None):
    """SAM records that cover a copy evenly, on alternating strands, with the methylation tags of a basecaller. The read names begin with `name`."""
    records = []
    end = len(copy.sequence) if end is None else end
    for number, first in enumerate(range(start + offset, end - length + 1, step)):
        begin, cigar, bases, places = copy.read(first, first + length)
        records.append([f"{name}_{number}", 16 * (number % 2), begin + 1, 60, cigar, bases, *methylation(copy, bases, places, reverse=number % 2)])
    return records


def methylation(copy, bases, places, reverse):
    """The tags MM, ML, and MN. They count the C of the read as it was sequenced, so from the end for a read of the other strand."""
    base = "G" if reverse else "C"
    order = range(len(bases) - 1, -1, -1) if reverse else range(len(bases))
    skips, chances, skipped = [], [], 0
    for index in order:
        if bases[index] != base:
            continue
        first = index - 1 if reverse else index
        if first >= 0 and bases[first:first + 2] == "CG" and places[index] is not None:
            skips.append(skipped)
            chances.append(METHYLATED if copy.is_methylated(places[index]) else UNMETHYLATED)
            skipped = 0
        else:
            skipped += 1
    listed = "".join(f",{skip}" for skip in skips)
    return f"MM:Z:C+h?{listed};C+m?{listed};", "ML:B:C" + "".join(f",{chance}" for chance in [2] * len(chances) + chances), f"MN:i:{len(bases)}"


def write_alignment(image, directory, chromosomes, records, sample="S1"):
    """Write genome.fa and alignment.bam with their indexes. `records` holds the reads of each chromosome by name."""
    (directory / "genome.fa").write_text("".join(f">{name}\n{sequence}\n" for name, sequence in chromosomes.items()))
    lines = ["@HD\tVN:1.6\tSO:coordinate", *(f"@SQ\tSN:{name}\tLN:{len(sequence)}" for name, sequence in chromosomes.items()), f"@RG\tID:R1\tSM:{sample}"]
    for name in chromosomes:
        for read, flag, position, quality, cigar, bases, *tags in sorted(records.get(name, []), key=lambda record: record[2]):
            lines.append("\t".join([read, str(flag), name, str(position), str(quality), cigar, "*", "0", "0", bases, "I" * len(bases), "RG:Z:R1", *tags]))
    lines += ["\t".join([read, "4", "*", "0", "0", "*", "*", "0", "0", "ACGT", "IIII", "RG:Z:R1"]) for read in records.get("*", [])]
    in_image(image, directory, "samtools faidx genome.fa; samtools view --bam --no-PG --write-index -o alignment.bam##idx##alignment.bam.bai -",
             input="\n".join([*lines, ""]))


# The invented man. Each variant that is on one copy only has that copy in TRUTH.

GENOME = {"chr1": invent(1, 36000), "chr2": invent(2, 32000), "chr3": invent(3, 8000), "chrX": invent("X", 16000), "chrY": invent("Y", 6000)}
PAR = {"chrX": (0, 7000), "chrY": (0, 2000)}
GAP = 14000, 20000  # No read of chr1 reaches from the last variant before it to the first one after it.
DIFFERENT_METHYLATION = 8000, 24000  # Only on the second copy of chr2. There are no variants between 9000 and 23000, so only the methylation joins both sides.
HEADER = """##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=check,Description="A person must look at it">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Change of the length">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position">
##INFO=<ID=CALLERS,Number=.,Type=String,Description="Callers that have this variant">
##INFO=<ID=GENOTYPES,Number=.,Type=String,Description="What each caller says itself">
##INFO=<ID=SAME_EVENT,Number=.,Type=String,Description="The records of the same event, found in another way">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality of the genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Reads of each allele">
##FORMAT=<ID=SQ,Number=1,Type=Integer,Description="Quality of the sample having the structural variant at all, by kanpig">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Set of near calls whose alleles the caller ordered. It is not the phase of a whole chromosome">
"""


class Man:
    """What is on both copies, and what the callers say about it."""

    def __init__(self):
        self.copies = {name: ([], []) for name in GENOME}
        self.records = []  # (chromosome, start, name, REF, ALT, FILTER, INFO, FORMAT, sample)
        self.truth = {}  # The copy of a variant by the name of its record
        self.unphased = {}  # Why a record cannot have a phase
        self.build()

    def put(self, chromosome, change, copy, name=None, genotype="0/1", status="PASS", why=None):
        """A small variant on a copy, or on both for 0."""
        for number in (1, 2) if copy == 0 else (copy,):
            self.copies[chromosome][number - 1].append(change)
        self.small(chromosome, change, name, genotype, status, why)
        if copy and not why:
            self.truth[name or f"{chromosome}_{change.start + 1}"] = copy

    def small(self, chromosome, change, name=None, genotype="0/1", status="PASS", why=None):
        self.add(chromosome, change.start, name, change.ref, change.alt, status, "CALLERS=deepvariant,longcalld", "GT:GQ:DP:AD", f"{genotype}:33:20:10,10", why)

    def large(self, chromosome, change, copy, name, genotype="0/1", why=None, on_copy=True):
        """A deletion or an insertion with its sequence, as the consensus of the callers writes it. kanpig gives some of them a phase of its own."""
        longer = len(change.alt) - len(change.ref)
        if on_copy:
            self.copies[chromosome][copy - 1].append(change)
        info = f"SVTYPE={'INS' if longer > 0 else 'DEL'};SVLEN={longer};END={change.end};CALLERS=sniffles2,cutesv;GENOTYPES=kanpig:{genotype}"
        self.add(chromosome, change.start, name, change.ref, change.alt, "PASS", info, "GT:GQ:SQ:PS:DP:AD", f"{genotype}:40:50:{change.start}:20:9,11", why)
        if not why:
            self.truth[name] = copy

    def add(self, chromosome, start, name, ref, alt, status, info, keys, values, why=None):
        name = name or f"{chromosome}_{start + 1}"
        self.records.append((chromosome, start, name, ref, alt, status, info, keys, values))
        if why:
            self.unphased[name] = why

    def build(self):
        source = random.Random("copies")
        sites = {"chr1": [*range(1000, GAP[0] + 1, 500), *range(GAP[1], 33001, 500)], "chr2": [*range(1000, 9001, 500), *range(23000, 29001, 500)],
                 "chrX": range(1000, 5001, 500)}
        chr1 = GENOME["chr1"]
        # The places of chr1 that have another variant than one that passes and can have a phase
        special = {4000: "tier", 4500: None, 5000: "genotype", 6000: "position", 22000: "bases", 23000: "type"}
        for chromosome, starts in sites.items():
            for start in starts:
                change, copy = snv(GENOME[chromosome], start), source.choice((1, 2))
                if chromosome != "chr1" or start not in special:
                    # LongPhase 2.1.1 never phases the last variant of a chromosome.
                    self.put(chromosome, change, copy, why="no_link" if start == starts[-1] else None)
        self.put("chr1", snv(chr1, 4000), 1, "one_tier", status="check", why="tier")
        self.put("chr1", snv(chr1, 4500), 0, "both_copies", genotype="1/1")
        self.put("chr1", snv(chr1, 5000), 2, "other_allele_unknown", genotype="./1", why="genotype")
        self.put("chr1", snv(chr1, 6000), 1, "with_neighbor")
        self.small("chr1", insertion(chr1, 6000, "TTG"), "same_position", why="position")
        self.small("chr1", Change(22000, chr1[22000], chr1[22000] + "NNA"), "open_bases", why="bases")
        self.put("chr1", Change(23000, chr1[23000:23003], "ACGT"[("ACGT".index(chr1[23000]) + 1) % 4] + chr1[23001] + "ACGT"[("ACGT".index(chr1[23002]) + 1) % 4]),
                 2, "two_changes", why="type")
        self.put("chr1", deletion(chr1, 9210, 4), 1, "small_deletion")
        self.put("chr1", insertion(chr1, 10210, "GATTA"), 2, "small_insertion")
        self.large("chr1", deletion(chr1, 7210, 200), 2, "sv_deletion", genotype="1|0")
        self.large("chr1", insertion(chr1, 25210, invent("inserted", 200)), 1, "sv_insertion")
        self.large("chr1", deletion(chr1, 27110, 300), 1, "sv_too_long", why="length")
        self.add("chr1", 30100, "sv_duplication", chr1[30100], "<DUP>", "PASS", "SVTYPE=DUP;SVLEN=900;END=31000;CALLERS=cutesv;SAME_EVENT=cnv_duplication",
                 "GT:GQ:SQ:PS:DP:AD", "./.:.:.:.:.:.", "genotype")
        self.add("chr1", 30000, "cnv_duplication", "N", "<DUP>", "PASS", "SVTYPE=DUP;SVLEN=1000;END=31000;CALLERS=cnvpytor;SAME_EVENT=sv_duplication", "GT", "./.", "genotype")
        # Alone on its chromosome, on one copy of the chrX outside of the pseudoautosomal regions, and there with two copies by mistake
        self.put("chr3", snv(GENOME["chr3"], 4000), 1, "alone", why="no_link")
        self.put("chrX", snv(GENOME["chrX"], 9000), 1, "one_copy", genotype="1")
        self.truth.pop("one_copy")
        self.small("chrX", snv(GENOME["chrX"], 10000), "wrong_genotype", why="copies")
        self.small("chrX", snv(GENOME["chrX"], 10500), "wrong_genotype_beside", why="copies")

    def alignments(self, length=5000, step=500, switch=None):
        """The reads of each copy. A read has the name of its chromosome and of its copy.

        With `switch`, half of the reads across this place of chr1 come from molecules that change from one copy to the other there.
        """
        records = {}
        for name, sequence in GENOME.items():
            if name == "chrY":
                records[name] = reads("chrY_1", Copy(sequence, []), length=3000, step=500, start=PAR[name][1])
                continue
            copies = [Copy(sequence, changes, [DIFFERENT_METHYLATION] if name == "chr2" and number else []) for number, changes in enumerate(self.copies[name])]
            records[name] = [read for number, copy in enumerate(copies, 1) if (name, number) != ("chrX", 2) for read in reads(f"{name}_{number}", copy, length, step, 137 * number)]
            if name == "chrX":
                records[name] += reads("chrX_2", copies[1], 5000, step, 274, end=PAR[name][1])  # From the chrY
        before, after = ([[change for change in changes if (change.start < (switch or 0)) == left] for changes in self.copies["chr1"]] for left in (True, False))
        mixed = [Copy(GENOME["chr1"], before[number] + after[1 - number]) for number in (0, 1)]
        crossing = [index for index, read in enumerate(records["chr1"]) if switch and read[2] < switch < read[2] + length]
        for index in crossing[::2]:
            name, flag, position, *_ = records["chr1"][index]
            copy = mixed[name.startswith("chr1_2")]
            start, cigar, bases, places = copy.read(position - 1, position - 1 + length)
            records["chr1"][index] = [f"{name}_switched", flag, start + 1, 60, cigar, bases, *methylation(copy, bases, places, flag)]
        records["*"] = ["unmapped_1", "unmapped_2"]
        return records

    def callset(self):
        contigs = "".join(f"##contig=<ID={name},length={len(sequence)}>\n" for name, sequence in GENOME.items())
        order = list(GENOME)
        lines = ["\t".join([name, str(start + 1), record, ref, alt, "50", status, info, keys, values]) + "\n"
                 for name, start, record, ref, alt, status, info, keys, values in sorted(self.records, key=lambda record: (order.index(record[0]), record[1]))]
        names = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "S1"])
        return "".join(["##fileformat=VCFv4.2\n", contigs, HEADER, names, "\n", *lines])


def karyotype(name="46,XY", sex_chromosomes="XY", reason=None):
    return json.dumps({"schema_version": 1, "karyotype": name, "sex_chromosomes": sex_chromosomes, "reason": reason, "autosome_depth": 20, "chromosomes": []}) + "\n"


def genes():
    """Genes as in the annotation of GENCODE, by what the callset has in them."""
    places = [
        ("BOTH1", "protein_coding", "chr1", 10700, 13800),  # Six variants of one block
        ("GAP1", "protein_coding", "chr1", 12800, 20600),  # On both sides of the gap
        ("TIER1", "protein_coding", "chr1", 3400, 4600),  # One variant of three has the tier check, and one is on both copies.
        ("FAR2", "lncRNA", "chr2", 8400, 23600),  # Only the methylation joins its two sides.
        ("ALONE3", "protein_coding", "chr3", 3000, 5000),
        ("NONE3", "protein_coding", "chr3", 6000, 7000),
        ("ONEX", "protein_coding", "chrX", 8000, 12000),
        ("PARX", "protein_coding", "chrX", 900, 5600),
        ("EVENT1", "protein_coding", "chr1", 7300, 7380),  # Inside a deletion of 200 bases, which begins outside of the gene
        ("OPEN1", "protein_coding", "chr1", 29800, 31200),  # A duplication that two callers found, each without a genotype, next to three variants
        ("SAME1", "protein_coding", "chr1", 5900, 6600),  # Three variants, two of them at the same position
    ]
    lines = ["##gff-version 3", "#description: invented"]
    for number, (name, kind, chromosome, start, end) in enumerate(places, 1):
        gene = f"ENSG{number:011}.1"
        for feature, parent in (("gene", f"ID={gene}"), ("transcript", f"ID=ENST{number:011}.1;Parent={gene}")):
            lines.append("\t".join([chromosome, "HAVANA", feature, str(start), str(end), ".", "+", ".", f"{parent};gene_id={gene};gene_type={kind};gene_name={name};level=2"]))
    return "\n".join([*lines, ""])


def write_files(image, directory, **options):
    """Write the reference, the alignment, and the callset of the man, and what is true about him."""
    man = Man()
    write_alignment(image, directory, GENOME, man.alignments(**options))
    (directory / "calls.vcf").write_text(man.callset())
    in_image(image, directory, "bgzip calls.vcf; tabix --preset vcf calls.vcf.gz")
    (directory / "karyotype.json").write_text(karyotype())
    (directory / "par.bed").write_text("".join(f"{name}\t{start}\t{end}\n" for name, (start, end) in PAR.items()))
    (directory / "genes.gff3.gz").write_bytes(gzip.compress(genes().encode(), mtime=0))
    (directory / "truth.json").write_text(json.dumps({"copy": man.truth, "unphased": man.unphased}, indent=1) + "\n")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=Path.home() / ".cache/ont-gwflow") as work:
        write_files(sys.argv[1], Path(work))
        for path in Path(work).iterdir():
            shutil.copy(path, sys.argv[2])
