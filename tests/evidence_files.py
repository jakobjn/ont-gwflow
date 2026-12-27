"""Everything that the earlier steps retain about one invented sample, as the integration reads it."""

import gzip

from gwflow_ont_module_result import Locus, ModuleResult

CONTIGS = {"chr1": 100_000, "chr2": 50_000, "chr21": 50_000, "chrX": 50_000, "chrY": 50_000, "chrM": 16_569, "chrUn_1": 1000}
PAR = [("chrX", 0, 10_000), ("chrY", 0, 10_000)]
NOT_CALLED = "chrM", "chrUn_1"  # DeepVariant and the callers of copy-number variants look only at the nuclear chromosomes.
CALLED = [name for name in CONTIGS if name not in NOT_CALLED]
FIELDS = {"CALLERS": ".", "MERGE": "1", "REGION": "1", "ERROR_MODES": ".", "SVTYPE": "1", "SVLEN": "1", "END": "1", "SAME_EVENT": ".", "UNPHASED": "1", "PHASE_VOTES": "2"}
TIERED = "".join([
    "##fileformat=VCFv4.2\n", '##FILTER=<ID=check,Description="A person must look at it">\n',
    *(f'##INFO=<ID={name},Number={number},Type={"Integer" if name in ("SVLEN", "END") else "String"},Description="As the earlier step says">\n' for name, number in FIELDS.items()),
    *(f'##FORMAT=<ID={name},Number=1,Type={kind},Description="As the earlier step says">\n' for name, kind in (("GT", "String"), ("GQ", "Integer"), ("PS", "Integer")))])
MOSAIC = TIERED.replace("##FORMAT=<ID=GT", '##FILTER=<ID=MOSAIC,Description="In a part of the cells">\n##INFO=<ID=ALT_SHARE,Number=1,Type=Float,Description="Share of the reads">\n##FORMAT=<ID=GT')
END = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def compressed(text):
    """As bgzip ends a file. bgzip and tabix read it like one of their own, apart from the lookup of a region."""
    return gzip.compress(text.encode(), mtime=0) + END


def small(contig, position, change="A>G", genotype="0/1", tier="PASS", name=None, **info):
    """A small variant with two kinds of evidence, or with one if the tier is `check`."""
    ref, _, alt = change.partition(">")
    known = {"CALLERS": "deepvariant,longcalld", "MERGE": "agree", "ERROR_MODES": "pileup,phased_consensus"}
    if tier == "check":
        known = {"CALLERS": "deepvariant", "MERGE": "one_caller", "ERROR_MODES": "pileup"}
    return [contig, position, name or f"v{contig[3:]}_{position}", ref, alt, "50", tier, known | info, genotype]


def large(contig, position, end, kind="DEL", genotype="0/1", tier="PASS", name=None, alt=None, **info):
    """A structural variant. `end` is the last base of it, or the length of an insertion."""
    known = {"SVTYPE": kind, "CALLERS": "sniffles2,longcalld", "MERGE": "one_callset", "ERROR_MODES": "read_signatures,phased_consensus"}
    if tier == "check":
        known |= {"CALLERS": "sniffles2", "ERROR_MODES": "read_signatures"}
    if kind not in ("INS", "BND"):
        known |= {"END": end, "SVLEN": position - end if kind == "DEL" else end - position}
    return [contig, position, name or f"sv{contig[3:]}_{position}", "N", alt or f"<{kind}>", ".", tier, known | info, genotype]


def depth_record(contig, start, end, kind="DEL", tier="check", **info):
    """A record that the tiers make of a copy-number variant."""
    known = {"SVTYPE": kind, "END": end, "SVLEN": start - end if kind == "DEL" else end - start, "CALLERS": "qdnaseq", "MERGE": "bypassed", "ERROR_MODES": "read_depth"}
    return [contig, start, f"depth_{kind}_{contig}_{start}_{end}", "N", f"<{kind}>", ".", tier, known | info, "./."]


def callset(records, sample="S1", header=TIERED, contigs=CONTIGS):
    order = [*contigs]
    lines = [header, *(f"##contig=<ID={name},length={length}>\n" for name, length in contigs.items()),
             "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", sample]) + "\n"]
    for contig, position, name, ref, alt, quality, tier, info, genotype in sorted(records, key=lambda record: (order.index(record[0]), record[1])):
        text = ";".join(f"{key}={value}" for key, value in info.items())
        call, _, block = genotype.partition(":")
        keys, values = ("GT:GQ:PS", f"{call}:40:{block or '.'}")
        lines.append("\t".join([contig, str(position), name, ref, alt, quality, tier, text, keys, values]) + "\n")
    return compressed("".join(lines))


def mosaic(contig, position, change="C>T", share=0.1):
    ref, _, alt = change.partition(">")
    return [contig, position, f"m{position}", ref, alt, ".", "MOSAIC;check", {"CALLERS": "longcalld", "MERGE": "mosaic", "ERROR_MODES": "phased_consensus", "ALT_SHARE": share}, "0|1:77"]


def gvcf(blocks=(), contigs=CONTIGS):
    """Blocks of reference calls. Each contig has a good one, except for these: (contig, start, end, quality, depth). Without a quality, DeepVariant writes nothing."""
    lines = ["##fileformat=VCFv4.2\n", *(f"##contig=<ID={name},length={length}>\n" for name, length in contigs.items()), "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"]
    for name in (name for name in contigs if name not in NOT_CALLED):
        place = 0
        for _, start, end, quality, depth in [*sorted(block for block in blocks if block[0] == name), (name, contigs[name], contigs[name], None, None)]:
            for first, last, how_sure, reads in ((place, start, 50, 30), (start, end, quality, depth)):
                if first < last and how_sure is not None:
                    lines.append(f"{name}\t{first + 1}\t.\tA\t<*>\t0\t.\tEND={last}\tGT:GQ:MIN_DP:PL\t0/0:{how_sure}:{reads}:0,1,2\n")
            place = end
    return compressed("".join(lines))


def karyotype(sexes="XX", name=None, contigs=CONTIGS, **copies):
    """The whole copies of each chromosome are 2, except for those that are given. None is unclear."""
    counts = {f"chr{number}": 2 for number in range(1, 23)} | ({"chrX": sexes.count("X"), "chrY": sexes.count("Y")} if sexes != "not_confident" else {"chrX": None, "chrY": None}) | copies
    if name is None:
        name = "not_confident" if None in counts.values() else f"46,{sexes}"
    return {"schema_version": 1, "karyotype": name, "sex_chromosomes": sexes, "reason": "It is not clear." if "not_confident" in (name, sexes) else None, "autosome_depth": 30, "chromosomes": [
        {"chromosome": chromosome, "depth": 30, "bins": 20, "copies": 1.6 if number is None else number, "low_copies": 1, "high_copies": 2, "whole_copies": number}
        for chromosome, number in counts.items()]}


def cnvs(regions=None, not_run=("spectre",), contigs=CONTIGS):
    """The document of the read depth. `regions` has (chromosome, start, end, reason), by default every called contig without a reason."""
    regions = [(name, 0, contigs[name], None) for name in contigs if name not in NOT_CALLED] if regions is None else regions
    return {"schema_version": 1, "error_mode": "read_depth", "not_assessed": [{"caller": caller, "reason": "It is switched off."} for caller in not_run], "cnvs": [], "regions": [
        {"caller": "qdnaseq", "chromosome": name, "start": start, "end": end, "expected_copies": 2, "reason": reason} for name, start, end, reason in regions]}


def blocks(*places):
    return "#contig\tstart\tend\tblock\tvariants\n" + "".join(f"{contig}\t{start}\t{end}\t{start + 1}\t5\n" for contig, start, end in places)


def phase_genes(genes, states={}):
    """The table of the phase. A gene is (contig, start, end, name)."""
    columns = "contig start end gene_id gene_name gene_type state heterozygous phased blocks largest_block weakest_link not_tried no_genotype".split()
    rows = [(contig, start, end, f"ENSG_{name}", name, "protein_coding", states.get(name, "complete"), 3, 3, 1, 3, 42, 0, 0) for contig, start, end, name in genes]
    return "".join("\t".join(map(str, row)) + "\n" for row in [columns, *rows])


def annotation(genes, exons={}):
    """The genes as a GFF3 file, with the exons of each by its name."""
    lines = ["##gff-version 3\n"]
    for contig, start, end, name in genes:
        rows = [("gene", start, end), *(("exon", first, last) for first, last in exons.get(name, ()))]
        lines += [f"{contig}\tHAVANA\t{kind}\t{first + 1}\t{last}\t.\t+\t.\tID={name}_{first};gene_id=ENSG_{name};gene_name={name};gene_type=protein_coding\n" for kind, first, last in rows]
    return gzip.compress("".join(lines).encode())


class Module:
    """The result of a module. `judged` has (locus, findings), or (locus, cause, reason)."""

    def __init__(self, name, *judged, sample="S1", limitations=("It is only an example.",)):
        self.document = ModuleResult(name, sample, [locus.record() for locus, *_ in judged], limitations)
        for locus, *judgment in judged:
            if len(judgment) == 1:
                self.document.assessed(locus.name, judgment[0])
            else:
                self.document.not_assessed(locus.name, *judgment)

    def text(self, path):
        self.document.write(path)
        return path.read_text()


def locus(name, *regions, decides=(), genes=()):
    return Locus(name, f"The question {name}", genes, regions, decides=decides)


NEVER = locus("GENE_C", ("chr1", 80_000, 85_000), decides=("small", "structural", "copy_number"), genes=("GENE_C",))
