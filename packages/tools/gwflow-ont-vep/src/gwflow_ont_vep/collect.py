"""Read what VEP says about each record, and notice each one about which it says nothing."""

import itertools
from urllib.parse import unquote

LONGEST_NAME = 200  # An HGVS name with a long inserted sequence is of no use to a reader.
CHOICES = {"MANE_Select": "mane_select", "MANE_Plus_Clinical": "mane_plus_clinical"}
LIMITATIONS = [
    "VEP reads the genes of GENCODE from a file and not from its own cache. So nothing here is about SIFT, PolyPhen, other predictions, regulatory elements, or known identifiers.",
    "The effect of a structural variant is only as exact as its ends. VEP does not know how a transcript is spliced after such a change.",
    "The basic set of GENCODE leaves out transcripts that are incomplete or unusual.",
]


def main(options):
    known = with_genes()
    versions = set()
    breakends = {}
    for name, effects in answers("breakends.annotated.vcf.gz", options["fields"], versions):
        breakends.setdefault(name, []).append(effects)
    others = answers("callset.annotated.vcf.gz", options["fields"], versions)
    following = next(others, None)
    with AnnotationResult("vep", "unknown", ["fasta", "genes_gff3"], LIMITATIONS) as result:
        for record in records("integrated.vcf.gz"):
            asked = places(record, known)
            if not asked:
                result.not_given(record, "GENCODE has no gene on this contig.")
                continue
            found = []
            if record.type == "BND":
                found = breakends.get(record.id, [])
            elif following and following[0] == record.id:
                found = [following[1]]
                following = next(others, None)
            if len(found) < len(asked) or None in found:
                result.no_answer(record, "VEP left it out of its result, and gives no reason.")
            elif effects := transcripts(record, itertools.chain(*found)):
                result.annotated(record, transcripts=effects)
            else:
                result.nothing(record)
    if following:
        raise RuntimeError("VEP has a record that it was not given, or has the records in another order")
    version, = versions
    result.document["version"] = version
    result.write()
    Path("versions.json").write_text(json.dumps({"ensembl-vep": version}, indent=2) + "\n")


def answers(path, names, versions):
    """The ID of each record with its effects, as a dict of the fields for each transcript. None instead of the effects if VEP has no answer."""
    layout = None
    with decompressed(path) as lines:
        for line in lines:
            if line.startswith("##VEP="):
                versions.add(re.match('##VEP="v([0-9.]+)"', line)[1])
            if line.startswith("##INFO=<ID=CSQ"):
                layout = re.search("Format: ([^\"]+)\"", line)[1].split("|")
            if line.startswith("#"):
                continue
            if layout != names:
                raise RuntimeError("VEP has other fields than those that it was asked for")
            fields = line.rstrip("\n").split("\t")
            found = re.search("(?:^|;)CSQ=([^;]+)", fields[7])
            yield fields[2], found and [dict(zip(names, entry.split("|"), strict=True)) for entry in found[1].split(",")]


def transcripts(record, effects):
    """One entry for each transcript. A breakend can hit one more than once."""
    found = {}
    for effect in effects:
        if not effect["Feature"]:
            continue  # It is between the genes.
        entry = found.setdefault(effect["Feature"], {
            "gene_id": effect["Gene"], "gene_name": effect["SYMBOL"] or effect["Gene"], "transcript_id": effect["Feature"], "choice": choice(effect), "consequences": [],
            "hgvsc": name_of_change(effect["HGVSc"]), "hgvsp": name_of_change(effect["HGVSp"]), "hgvs_offset": int(effect["HGVS_OFFSET"] or 0), "exon": None, "intron": None,
            "protein_position": effect["Protein_position"] or None if record.kind == "small" else None})
        entry["consequences"] += [term for term in effect["Consequence"].split("&") if term not in entry["consequences"]]
        entry["exon"] = entry["exon"] or effect["EXON"] or None
        entry["intron"] = entry["intron"] or effect["INTRON"] or None
    return [*found.values()]


def choice(effect):
    for tag, name in CHOICES.items():
        if tag in effect["MANE"].split("&"):
            return name
    return "canonical" if effect["CANONICAL"] == "YES" else None


def name_of_change(name):
    """c.272A>C from ENST00000270142.11:c.272A>C. The transcript has a field of its own."""
    change = unquote(name.partition(":")[2])
    return change if 0 < len(change) <= LONGEST_NAME else None


run(main)
