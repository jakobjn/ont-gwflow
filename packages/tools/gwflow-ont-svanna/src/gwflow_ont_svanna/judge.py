"""Give SvAnna the structural variants and the symptoms of one sample, and read the place of each variant in its list."""

import functools
import math
import zipfile

DATABASE = "svanna_db.mv.db", "gencode.v38.genes.json.gz"
ONTOLOGY = "hp.json", "phenotype.hpoa", "mim2gene_medgen", "hgnc_complete_set.txt", "term-pair-similarity.csv.gz"
READS = ["svanna_db", "svanna_similarity", "hpo_json", "hpo_annotations", "mim2gene", "gene_names"]
HEADER = """##fileformat=VCFv4.2
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">
##INFO=<ID=END,Number=1,Type=Integer,Description="Last base">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Change of the length">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample
"""
LIMITATIONS = [
    "SvAnna orders the variants by their effect on genes and enhancers and by the symptoms. The place is no classification, and says nothing about a disease whose symptoms the referral does not name.",
    "It also gives a score to a variant that changes a gene without any link to the symptoms, so a place, even the first one, does not say that the symptoms fit.",
    "It does not know on how many copies a variant is, or if the parents have it.",
    "Its genes are those of GENCODE 38, and not those of the reference bundle.",
    "Its license allows only non-commercial use, and says that nobody should rely on it for a diagnosis.",
]


def main(options):
    {"prepare": prepare, "collect": collect}[options.pop("step")](**options)


@functools.cache  # It is needed for each record.
def symptoms():
    """The terms that SvAnna gets, and how many the referral has, as `prepare` wrote them."""
    return json.loads(Path("terms.json").read_text())


def why_not_given(record):
    """Why SvAnna does not get this record, and whether that holds for its whole class. None if it gets it."""
    if record.kind == "small":
        return "SvAnna gets only structural variants.", True
    if not symptoms()["used"]:
        return "The referral has no HPO term that SvAnna knows, and without one SvAnna gives every variant the score 0.", True
    if record.type == "INS" and record.length is None:
        return "SvAnna needs the length of an insertion, and nobody knows it.", False
    if record.type == "BND" and (mate := re.search(r"[\[\]](.+):", record.alt)) and mate[1] == record.contig:
        return "SvAnna gives no score to a breakend whose other end is on the same contig.", False
    return None


# Before SvAnna


def prepare():
    unpack()
    for name in ONTOLOGY:
        Path("data/phenotype", name).symlink_to(Path("../..", name))
    if release_of_table("term-pair-similarity.csv.gz") != release_of_diseases("phenotype.hpoa"):
        raise Refused("The similarity table belongs to another release of phenotype.hpoa")
    given = json.loads(Path("referral.json").read_text())["hpo_terms"]
    current = current_terms()
    used = sorted({current[term] for term in given if term in current})
    Path("terms.json").write_text(json.dumps({"used": used, "given": len(given), "unknown": sum(term not in current for term in given)}))
    wanted = [as_line(record) for record in records("integrated.vcf.gz") if not why_not_given(record)]
    if wanted:
        Path("given.vcf").write_text(HEADER + "".join(wanted))
        Path("phenopacket.json").write_text(json.dumps(phenopacket(used)))


def unpack():
    """Only the two files that SvAnna reads, whatever else the archive has."""
    Path("data/phenotype").mkdir(parents=True)
    try:
        with zipfile.ZipFile("svanna.zip") as archive:
            for name in DATABASE:
                if name not in archive.namelist():
                    raise Refused(f"The database of SvAnna has no {name}")
                archive.extract(name, "data")
    except (zipfile.BadZipFile, EOFError):
        raise Refused("The database of SvAnna is no complete zip archive") from None


def current_terms():
    """The ID that hp.json has now, by each ID that it knows. SvAnna stops at a term that it does not know."""
    current, successors = {}, {}
    for node in json.loads(Path("hp.json").read_text())["graphs"][0]["nodes"]:
        prefix, _, number = node["id"].rpartition("/HP_")
        if not prefix:
            continue
        term, meta = f"HP:{number}", node.get("meta", {})
        properties = [(entry["pred"].rpartition("/")[2], entry["val"]) for entry in meta.get("basicPropertyValues", ())]
        if meta.get("deprecated"):
            successors |= {term: value for name, value in properties if name == "IAO_0100001"}  # Its "term replaced by"
        else:
            current |= {term: term} | {value: term for name, value in properties if name == "oboInOwl#hasAlternativeId"}
    return current | {old: current[new] for old, new in successors.items() if new in current}


def as_line(record):
    """SvAnna leaves out a deletion with a positive length, and lowers a record with another FILTER than PASS. So it gets both from here. It does not use the genotype."""
    ref, alt, info = "N", f"<{record.type}>", f"SVTYPE={record.type}"
    if record.type == "BND":
        ref, alt = record.ref, record.alt
    else:
        if record.type == "INS":
            length = record.length
        elif record.type == "DEL":
            length = record.position - record.end
        elif record.type == "INV":
            length = 0
        else:
            length = record.end - record.position
        info += f";END={record.end};SVLEN={length}"
    return f"{record.contig}\t{record.position}\t{record.id}\t{ref}\t{alt}\t.\tPASS\t{info}\tGT\t0/1\n"


def phenopacket(terms):
    return {"id": "sample", "subject": {"id": "sample"}, "phenotypicFeatures": [{"type": {"id": term}} for term in terms],
            "metaData": {"created": "2026-01-01T00:00:00Z", "createdBy": "gwflow-ont-svanna", "resources": [], "phenopacketSchemaVersion": "2.0"}}


# After SvAnna


def collect(frequent_share):
    version = re.search(r"v([0-9.]+[0-9])", Path("version.txt").read_text())[1]
    terms = symptoms()
    unknown = [f"SvAnna's version of HPO does not have {terms['unknown']} of the {terms['given']} HPO terms of the referral, so it did not use them."] if terms["unknown"] else []
    statements = statements_of("judged/result.tsv", frequent_share) if Path("given.vcf").exists() else {}
    with AnnotationResult("svanna", version, READS, LIMITATIONS + unknown) as result:
        for record in records("integrated.vcf.gz"):
            if reason := why_not_given(record):
                result.not_given(record, *reason)
            elif record.id not in statements:
                result.no_answer(record, "SvAnna left it out of its result, and gives the reason only in its messages.")
            elif statement := statements.pop(record.id):
                result.annotated(record, statements=[statement])
            else:
                result.nothing(record)
    if statements:
        raise RuntimeError("SvAnna has a record that it was not given")
    result.write()
    Path("versions.json").write_text(json.dumps({"svanna": version}, indent=2) + "\n")


def statements_of(path, frequent_share):
    """The place of each variant by its ID, or None for a variant without a score. SvAnna marks the frequent ones and leaves them where they are, so they are moved behind the others here."""
    scores, found = {}, {}
    with open(path) as lines:
        columns = next(lines).rstrip("\n").split("\t")
        for line in lines:
            row = dict(zip(columns, line.rstrip("\n").split("\t"), strict=True))
            score = float(row["psv"])
            if not math.isnan(score):
                scores[row["id"]] = "freq" in row["failed_filters"], score
                found[row["id"]] = None
    ordered = sorted((frequent, -score, name) for name, (frequent, score) in scores.items() if score > 0)
    place, before = 0, None
    for number, (frequent, score, name) in enumerate(ordered, 1):
        if (frequent, score) != before:  # The same score has the same place.
            place, before = number, (frequent, score)
        text = f"SvAnna puts it at place {place} of {len(ordered)}, with the score {-score:.4g}"
        if frequent:
            text += f". It comes after all others, because a collection of SvAnna has a similar one with a share of more than {100 * frequent_share:.4g}%"
        found[name] = {"name": "place", "gene_name": None, "value": place, "text": text}
    return found


run(main)
