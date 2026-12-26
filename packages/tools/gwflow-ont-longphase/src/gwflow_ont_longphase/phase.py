"""Phase a merged callset once, and count the phased variants of each gene.

It reads calls.vcf.gz, karyotype.json, genes.gff3.gz, par.bed, genome.fa, alignment.bam, and methylation.vcf.gz, and writes phased.vcf.gz,
blocks.bed, genes.tsv, and metrics.json. LongPhase gets small files with only the variants that it can phase, and gives back a phase for each. So no other
record of the callset can be lost or changed.
"""

from collections import Counter, namedtuple
from dataclasses import dataclass, field
from itertools import groupby

AUTOSOMES = {f"chr{number}" for number in range(1, 23)}
SEX_CHROMOSOMES = "chrX", "chrY"
REASONS = "tier", "genotype", "copies", "bases", "type", "length", "position", "no_link"
Phase = namedtuple("Phase", "genotype block votes_for votes_against")
NOTHING = "nothing_to_phase"  # Both copies are the same, or there is only one.
HEADER = [
    '##INFO=<ID=UNPHASED,Number=1,Type=String,Description="Why the variant has no phase: tier (only some values of FILTER are phased), genotype (it does not '
    'state one copy with the variant and one like the reference), copies (the sample does not have two copies there, or it is not known), bases (an allele has open '
    'bases), type (LongPhase cannot phase such a variant), length (it is too long), position (another variant at the same position was phased instead), or no_link '
    '(LongPhase found no reliable link to another variant)">',
    '##INFO=<ID=PHASE_VOTES,Number=2,Type=Float,Description="Votes for and against the phase of the variant, by LongPhase. Each earlier variant with a clear link has '
    'about 20 votes, so with fewer the order hangs on a weak link. The first variant of a block has none">',
    '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase block. The first copy of two variants is the same one only if they are on the same chromosome and in the same block">',
]
GENE_COLUMNS = "contig", "start", "end", "gene_id", "gene_name", "gene_type", "state", "heterozygous", "phased", "blocks", "largest_block", "weakest_link", "not_tried", "no_genotype"
STATES = "complete", "partial", "none", "nothing_to_phase", "not_two_copies"


def main(options):
    contigs = read_contigs()
    copies = Copies(contigs)
    _, records = read_vcf("calls.vcf.gz", options["sample"])
    phases = phase(options, contigs, copies, records)
    genes = read_genes("genes.gff3.gz", contigs)
    counts, blocks = write_callset(options, copies, phases, genes)
    write_blocks(blocks)
    write_genes(genes, copies)
    write_metrics(genes, copies, counts, blocks)


class Copies:
    """How many copies of each part of the genome the sample has, as far as the depth of the reads shows it."""

    def __init__(self, contigs):
        with open("karyotype.json") as document:
            karyotype = json.load(document)
        if karyotype["schema_version"] != 1:
            raise Refused("karyotype.json has a schema version that this Task does not know")
        # An autosome without a clear number counts as two copies, like in the genotypes of the callers.
        self.counts = {name: 2 for name in contigs if name in AUTOSOMES}
        if karyotype["karyotype"] == "not_confident":
            measured = {row["chromosome"]: row["copies"] for row in karyotype["chromosomes"]}
            self.counts |= {name: round(measured[name]) for name in self.counts if measured.get(name) is not None}
        else:
            changes = Counter(re.findall(r",([+-])([0-9]+)", karyotype["karyotype"]))
            self.counts = {name: 2 + changes["+", name[3:]] - changes["-", name[3:]] for name in self.counts}
        self.par = {}
        if any(name in contigs for name in SEX_CHROMOSOMES):
            self.par = read_regions("par.bed")
            # Nothing is assumed about the sex chromosomes if they are not clear.
            if (sexes := karyotype["sex_chromosomes"]) != "not_confident":
                self.counts |= {"chrX": sexes.count("X"), "chrY": sexes.count("Y"), "par": len(sexes)}

    def are_two(self, chromosome, position):
        """A pseudoautosomal region has a copy on each sex chromosome."""
        if any(start <= position < end for start, end in self.par.get(chromosome, ())):
            chromosome = "par"
        return self.counts.get(chromosome) == 2


def read_regions(path):
    regions = {}
    with open(path) as lines:
        for line in lines:
            if line.strip() and not line.startswith("#"):
                name, start, end = line.rstrip("\n").split("\t")[:3]
                regions.setdefault(name, []).append((int(start), int(end)))
    return regions


def split_genotype(record):
    return sorted(re.split("[/|]", record.values.split(":", 1)[0]))


def is_heterozygous(record):
    return split_genotype(record) == ["0", "1"]


def is_large(record):
    return "SVTYPE=" in record.info


def kind_of(record):
    """How LongPhase writes a variant: a change of one base, an insertion or a deletion of bases that are known, or a structural variant with a length."""
    if is_large(record):
        info = dict(item.partition("=")[::2] for item in record.info.split(";"))
        return info["SVTYPE"], abs(int(info.get("SVLEN", 0)))
    lengths = len(record.ref), len(record.alt)
    if lengths == (1, 1):
        return "base", 0
    return "indel" if 1 in lengths else "other", 0


def why_not(record, options, copies):
    """The reason why LongPhase does not get a record, or None."""
    alleles = split_genotype(record)
    if "." not in alleles and len(set(alleles)) == 1:
        return NOTHING
    if alleles != ["0", "1"]:
        return "genotype"
    if record.tier not in options["tiers"]:
        return "tier"
    if not copies.are_two(record.chromosome, int(record.position) - 1):
        return "copies"
    kind, length = kind_of(record)
    if kind in ("INS", "DEL"):
        return None if 0 < length <= options["max_sv_length"] else "length"
    if kind not in ("base", "indel"):
        return "type"
    return None if re.fullmatch("[ACGTacgt]+", record.ref + record.alt) else "bases"


def phase(options, contigs, copies, records):
    """The phase of each variant that LongPhase got, by the number of its record, or None if LongPhase found none."""
    small, large = [], []
    ranks = "base", "indel", "INS", "DEL"
    candidates = ((number, record) for number, record in enumerate(records) if why_not(record, options, copies) is None)
    # LongPhase knows one variant at a position, and drops the others without a message.
    for (chromosome, position), found in groupby(candidates, key=lambda item: (item[1].chromosome, int(item[1].position))):
        if chromosome not in contigs:
            raise Refused("The callset has a contig that the reference does not have")
        number, record = min(found, key=lambda item: ranks.index(kind_of(item[1])[0]))
        kind, length = kind_of(record)
        if kind in ("INS", "DEL"):
            large.append((chromosome, position, number, "N", f"<{kind}>", ".", "PASS", f"SVTYPE={kind};SVLEN={length if kind == 'INS' else -length}", "GT", "0/1"))
        else:
            small.append((chromosome, position, number, record.ref, record.alt, ".", "PASS", ".", "GT", "0/1"))
    write_calls("small.vcf", contigs, small)
    write_calls("large.vcf", contigs, large)
    arguments = ["--ont", "--indels", "-s", "small.vcf", "--sv-file", "large.vcf", "-b", "alignment.bam", "-r", "genome.fa", "-t", options["cores"], "-o", "longphase"]
    if options["use_methylation"]:
        choose_methylation(copies, {(row[0], row[1]) for row in small + large})
        arguments += ["--mod-file", "methylation.vcf"]
    longphase("phase", *arguments)
    phases = read_phases("longphase.vcf") | read_phases("longphase_SV.vcf")
    if phases.keys() != {row[2] for row in small + large}:
        raise Refused("The numbers do not add up: LongPhase did not give back every variant")
    return phases


def read_phases(path):
    phases = {}
    with open(path) as lines:
        for line in lines:
            if line.startswith("#"):
                continue
            _, _, number, _, _, _, _, info, keys, values = line.rstrip("\n").split("\t")
            call = dict(zip(keys.split(":"), values.split(":")))
            phases[int(number)] = None
            if call["GT"] in ("0|1", "1|0"):
                votes = [float(vote) for vote in re.findall("(?:^|;)H[12]=([^;]+)", info)]  # For 0|1, and for 1|0
                phases[int(number)] = Phase(call["GT"], int(call["PS"]), *(votes if call["GT"] == "0|1" else reversed(votes)))
    return phases


def choose_methylation(copies, taken):
    """Keep the methylation that can tell the two copies apart.

    In a woman, each cell has one inactive chrX, which is not the same in all cells. So a difference there can be between cells instead of copies.
    """
    with gzip.open("methylation.vcf.gz", "rt") as lines, open("methylation.vcf", "w") as chosen:
        for line in lines:
            if not line.startswith("#"):
                chromosome, position, _ = line.split("\t", 2)
                if chromosome in SEX_CHROMOSOMES or not copies.are_two(chromosome, int(position) - 1) or (chromosome, int(position)) in taken:
                    continue
            chosen.write(line)


@dataclass(slots=True)
class Variant:
    """What became of a record. `reason` says why it has no phase."""

    start: int
    end: int
    heterozygous: bool
    tried: bool
    reason: str | None
    phase: Phase | None


@dataclass(slots=True)
class Gene:
    chromosome: str
    start: int
    end: int
    names: tuple  # ID, name, and type
    phased: Counter = field(default_factory=Counter)  # Variants by block
    weakest_link: float | None = None
    heterozygous: int = 0
    not_tried: int = 0
    no_genotype: int = 0

    def add(self, variant):
        self.heterozygous += variant.heterozygous
        self.not_tried += variant.heterozygous and not variant.tried
        self.no_genotype += variant.reason == "genotype"
        if variant.phase:
            # The votes of the first variant of a block are about variants before the gene.
            if variant.phase.block in self.phased:
                votes = variant.phase.votes_for - variant.phase.votes_against
                self.weakest_link = votes if self.weakest_link is None else min(self.weakest_link, votes)
            self.phased[variant.phase.block] += 1

    @property
    def largest_block(self):
        return max(self.phased.values(), default=0)

    def state(self, copies):
        if not copies.are_two(self.chromosome, self.start) or not copies.are_two(self.chromosome, self.end - 1):
            return "not_two_copies"
        if self.heterozygous < 2:
            return "nothing_to_phase"
        if self.largest_block == self.heterozygous:
            return "complete"
        return "partial" if self.largest_block > 1 else "none"


class GenesOfContig:
    """Give each variant of a contig to its genes. Both are sorted by their start, so a variant is compared only with the genes near it."""

    def __init__(self, genes):
        self.waiting = genes[::-1]
        self.open = []
        self.reaching = []  # Variants that begin before the next gene, and reach into it

    def add(self, variant):
        self.open_until(variant.start)
        self.open = [gene for gene in self.open if gene.end > variant.start]
        for gene in self.open:
            gene.add(variant)
        if self.waiting and variant.end > self.waiting[-1].start:
            self.reaching.append(variant)

    def open_until(self, position):
        while self.waiting and self.waiting[-1].start <= position:
            gene = self.waiting.pop()
            self.reaching = [variant for variant in self.reaching if variant.end > gene.start]
            for variant in self.reaching:
                gene.add(variant)
            self.open.append(gene)

    def finish(self):
        self.open_until(float("inf"))


def read_genes(path, contigs):
    """The genes of an annotation by contig, sorted by their start."""
    genes = {}
    with gzip.open(path, "rt") as lines:
        for line in lines:
            if line.startswith("#"):
                continue
            chromosome, _, feature, start, end, _, _, _, attributes = line.rstrip("\n").split("\t")
            if feature == "gene" and chromosome in contigs:
                found = dict(item.partition("=")[::2] for item in attributes.split(";"))
                genes.setdefault(chromosome, []).append(Gene(chromosome, int(start) - 1, int(end), (found["gene_id"], found["gene_name"], found["gene_type"])))
    if not genes:
        raise Refused("The annotation has no gene on a contig of the reference")
    return {name: sorted(genes[name], key=lambda gene: (gene.start, gene.end)) for name in contigs if name in genes}


@dataclass
class Block:
    start: int
    end: int
    variants: int = 0


def end_of(record):
    info = re.search(r"(?:^|;)END=([0-9]+)", record.info)
    return max(int(record.position) - 1 + len(record.ref), int(info[1]) if info else 0)


def judge(number, record, options, copies, phases):
    reason, phase = why_not(record, options, copies), None
    tried = reason is None and number in phases
    if tried:
        phase = phases[number]
        reason = None if phase else "no_link"
    elif reason is None:
        reason = "position"
    return Variant(int(record.position) - 1, end_of(record), is_heterozygous(record), tried, reason, phase)


def write_callset(options, copies, phases, genes):
    """Write every record again with what became of it. Return the number of small and of large variants by their outcome, and the blocks."""
    header, records = read_vcf("calls.vcf.gz", options["sample"])
    counts, blocks, read = {"small": Counter(), "large": Counter()}, {}, 0
    with pysam.BGZFile("phased.vcf.gz", "w") as output:
        kept = [line for line in header if not line.startswith("##FORMAT=<ID=PS,")]
        write(output, *kept, *HEADER, "\t".join([*NAMES, options["sample"]]))
        for chromosome, found in groupby(enumerate(records), key=lambda item: item[1].chromosome):
            of_contig = GenesOfContig(genes.get(chromosome, []))
            for number, record in found:
                variant = judge(number, record, options, copies, phases)
                write(output, "\t".join(with_phase(record, variant)))
                of_contig.add(variant)
                counts["large" if is_large(record) else "small"][variant.reason or "phased"] += 1
                if variant.phase:
                    block = blocks.setdefault((chromosome, variant.phase.block), Block(variant.start, variant.end))
                    block.end = max(block.end, variant.end)
                    block.variants += 1
                read += 1
            of_contig.finish()
    if sum(phase is not None for phase in phases.values()) != sum(count["phased"] for count in counts.values()):
        raise Refused("The numbers do not add up: the phased callset has another number of phased variants than LongPhase gave")
    with gzip.open("phased.vcf.gz", "rt") as lines:
        if sum(not line.startswith("#") for line in lines) != read:
            raise Refused("The numbers do not add up: the phased callset has another number of records than the callset")
    return counts, blocks


def write(output, *lines):
    output.write("".join(f"{line}\n" for line in lines).encode())


def with_phase(record, variant):
    """The fields of a record with the phase of LongPhase. The order that a caller gave to a few near variants is removed."""
    call = dict(zip(record.keys.split(":"), record.values.split(":")))
    call |= {"GT": "/".join(split_genotype(record)), "PS": "."}
    info = [] if record.info == "." else [record.info]
    if variant.phase:
        call |= {"GT": variant.phase.genotype, "PS": str(variant.phase.block)}
        info.append(f"PHASE_VOTES={variant.phase.votes_for:g},{variant.phase.votes_against:g}")
    elif variant.reason != NOTHING:
        info.append(f"UNPHASED={variant.reason}")
    return [*record[:7], ";".join(info) or ".", ":".join(call), ":".join(call.values())]


def write_blocks(blocks):
    with open("blocks.bed", "w") as output:
        output.write("#contig\tstart\tend\tblock\tvariants\n")
        for (chromosome, name), block in blocks.items():
            output.write(f"{chromosome}\t{block.start}\t{block.end}\t{name}\t{block.variants}\n")


def write_genes(genes, copies):
    with open("genes.tsv", "w") as output:
        output.write("\t".join(GENE_COLUMNS) + "\n")
        for gene in (gene for found in genes.values() for gene in found):
            weakest_link = "." if gene.weakest_link is None else f"{gene.weakest_link:g}"
            output.write("\t".join(map(str, (gene.chromosome, gene.start, gene.end, *gene.names, gene.state(copies), gene.heterozygous, gene.phased.total(), len(gene.phased),
                                             gene.largest_block, weakest_link, gene.not_tried, gene.no_genotype))) + "\n")


def write_metrics(genes, copies, counts, blocks):
    states = {"all": Counter(), "protein_coding": Counter()}
    for gene in (gene for found in genes.values() for gene in found):
        states["all"][gene.state(copies)] += 1
        states["protein_coding"][gene.state(copies)] += gene.names[2] == "protein_coding"
    lengths = sorted((block.end - block.start for block in blocks.values()), reverse=True)
    with open("metrics.json", "w") as output:
        json.dump({
            "schema_version": 1,
            "variants": {kind: {name: count[name] for name in ("phased", *REASONS, NOTHING)} for kind, count in counts.items()},
            "blocks": {"count": len(lengths), "bases": sum(lengths), "n50": n50(lengths)},
            "genes": {group: {state: found[state] for state in STATES} for group, found in states.items()},
        }, output, indent=2)
        output.write("\n")


def n50(lengths):
    """The length of the shortest of the longest blocks that have half of the bases of all blocks together. 0 without a block."""
    covered = 0
    for length in lengths:
        covered += length
        if 2 * covered >= sum(lengths):
            return length
    return 0


if __name__ == "__main__":
    run(main)
