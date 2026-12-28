"""The files of the integrated callset of one invented sample, as the annotation and the ranking read them."""

import gzip
import json

from evidence_files import CONTIGS, compressed
from gwflow_ont_integrated_callset import GENE_COLUMNS, INFO

EARLIER = {"CALLERS": ".", "SVTYPE": "1", "SVLEN": "1", "END": "1", "DUPLICATED": "2", "SAME_EVENT": "."}
GENES = [("chr1", 10_000, 20_000, "GENE_A"), ("chr1", 40_000, 50_000, "GENE_B"), ("chr1", 81_000, 84_000, "GENE_C"), ("chrX", 20_000, 30_000, "GENE_X"), ("chrM", 100, 1000, "MT-A")]


def record(contig, position, change="A>G", genotype="0/1", tier="PASS", name=None, zygosity=None, copies="2", **info):
    """A small variant, or with `type` a structural one. `genotype` can have a phase set, as in 0|1:900."""
    ref, _, alt = change.partition(">")
    call, _, block = genotype.partition(":")
    kind = "small"
    if "SVTYPE" in info:
        kind, ref, alt = "structural", "N" if change == "A>G" else ref, f"<{info['SVTYPE']}>" if change == "A>G" else alt
    if zygosity is None:
        # After splitting 1/2, each record has an open allele (./1). The other copy has a different allele.
        alleles = set(call.replace("|", "/").split("/"))
        zygosity = "homozygous" if alleles == {"1"} else "heterozygous" if "1" in alleles else "unknown"
    fields = {"CALLERS": "deepvariant", "CLASS": kind, "EXPECTED_COPIES": copies, "ZYGOSITY": zygosity} | info
    if tier != "PASS":
        fields.setdefault("WHY_CHECK", "one_error_mode")
    name = name or f"{'v' if kind == 'small' else 'sv'}{contig[3:]}_{position}"
    return [contig, position, name, ref, alt, "50", tier, fields, call, block or "."]


def deletion(contig, start, end, **options):
    """A deletion of the bases start (at 0) to end."""
    return record(contig, start, SVTYPE="DEL", END=end, SVLEN=start - end, **options)


def depth_deletion(contig, start, end, **options):
    return deletion(contig, start, end, name=f"depth_DEL_{contig}_{start}_{end}", CLASS="copy_number", genotype="./.", tier="check", **options)


def second_copy(contig, start, end, at, **options):
    """An insertion behind the base `at` that is a second copy of the bases start (at 0) to end, as the consensus writes it. Its own bases are invented."""
    return record(contig, at, "A>A" + ("ACGT" * (end - start))[:end - start], SVTYPE="INS", END=at, SVLEN=end - start, DUPLICATED=f"{start + 1},{end}", **options)


def callset(records, contigs=CONTIGS):
    lines = ["##fileformat=VCFv4.2\n", '##FILTER=<ID=PASS,Description="All filters passed">\n', '##FILTER=<ID=check,Description="A person must look at it">\n',
             '##FILTER=<ID=MOSAIC,Description="In a part of the cells">\n',
             *(f'##INFO=<ID={name},Number={number},Type={"Integer" if name in ("SVLEN", "END", "DUPLICATED") else "String"},Description="As the earlier step says">\n' for name, number in EARLIER.items()),
             *(f'##INFO=<ID={name},Number={number},Type={kind},Description="{text}">\n' for name, (number, kind, text) in INFO.items()),
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n', '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n',
             *(f"##contig=<ID={name},length={length}>\n" for name, length in contigs.items()), "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"]
    order = [*contigs]
    for contig, position, name, ref, alt, quality, tier, info, call, block in sorted(records, key=lambda record: (order.index(record[0]), record[1])):
        lines.append("\t".join([contig, str(position), name, ref, alt, quality, tier, ";".join(f"{key}={value}" for key, value in info.items()), "GT:PS", f"{call}:{block}"]) + "\n")
    return compressed("".join(lines))


def genes(places=GENES, **changes):
    """A line for each gene. Everything was looked at, except for what `changes` says about a gene by its name."""
    rows = []
    for contig, start, end, name in places:
        row = {"contig": contig, "start": start, "end": end, "gene_id": f"ENSG_{name}.1", "gene_name": name, "gene_type": "protein_coding", "copies": "2", "phase": "complete", "phase_weakest_link": "42",
               "phase_no_genotype": "0", "modules": "."}
        for question in ("small", "structural", "copy_number"):
            row |= {question: "yes", f"{question}_share": "1", f"{question}_reasons": "."}
        rows.append(row | {"small_exon_share": "1"} | changes.get(name, {}))
    return "".join("\t".join(str(value) for value in row) + "\n" for row in [GENE_COLUMNS, *([row[name] for name in GENE_COLUMNS] for row in rows)])


def module(name, locus, *found, genes=(), regions=(("chr1", 0, 100),), limitations=("It is only an example.",)):
    """The findings of a module at one locus. Each of `found` is (kind, summary, records)."""
    places = [dict(zip(("chromosome", "start", "end"), region)) for region in regions]
    findings = [{"id": f"{name}/{locus}/{number}", "kind": kind, "summary": summary, "regions": places, "details": {}, "records": [*records], "confirm": []}
                for number, (kind, summary, *records) in enumerate(found, 1)]
    return {"module": name, "loci": [{"name": locus, "title": f"The question {locus}", "genes": [*genes], "regions": places, "decides": [], "state": "finding" if found else "no_finding",
                                      "not_assessed": None, "findings": findings}], "measurements": [], "limitations": [*limitations]}


def findings(*modules):
    return {"schema_version": 1, "sample": "S1.A3", "karyotype": "46,XX", "sex_chromosomes": "XX", "copies": [], "callers_not_run": [],
            "confirmation_rules": [{"name": "not_validated", "reason": "Nothing is validated yet.", "records": 0, "findings": 0}], "modules": [*modules], "limitations": ["It is only an example."]}


def files(records, *modules, **changes):
    """The files of the integrated callset that later steps read, by their field in IntegratedCallset."""
    return {"vcf": callset(records), "findings": findings(*modules), "genes": genes(**changes)}


def annotated_records(path):
    """The fields of each record of a VCF file by its ID."""
    found = {}
    with gzip.open(path, "rt") as lines:
        for line in lines:
            if not line.startswith("#"):
                fields = line.rstrip("\n").split("\t")
                found[fields[2]] = dict(item.partition("=")[::2] for item in fields[7].split(";")) | {"line": fields}
    return found


def json_lines(path):
    text = gzip.open(path, "rt").read() if str(path).endswith(".gz") else path.read_text()
    return [json.loads(line) for line in text.splitlines()]


def open_to_others(run, secret):
    """The files of a run directory that other users can read and that have `secret` in them, also compressed ones. Each test calls it with the name of a variant."""
    readable = [path for name in (".gwf", "work", "results") for path in (run.path / name).rglob("*") if path.is_file() and not path.is_symlink() and path.stat().st_mode & 0o007]
    assert readable, "No file is readable, not even a job log. The umask of this test closes them."
    contents = ((path, path.read_bytes()) for path in readable)
    return [path for path, content in contents if secret.encode() in (gzip.decompress(content) if content.startswith(b"\x1f\x8b") else content)]
