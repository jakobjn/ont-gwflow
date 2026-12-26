"""Write the deletions and duplications as AnnotSV needs them, and read which class it gives to each."""

import csv

TYPES = "DEL", "DUP"
CONTIGS = {f"chr{name}" for name in (*range(1, 23), "X", "Y")}
LIMITATIONS = [
    "AnnotSV follows the ACMG and ClinGen rules for copy-number variants by itself. No person has looked at the class, and it is about the variant and not about this patient.",
    "It does not know on how many copies the variant is, or if the parents have it.",
]


def main(options):
    {"prepare": prepare, "collect": collect}[options["step"]]()


def why_not_given(record):
    """Why AnnotSV does not get this record, and whether that holds for its whole class. None if it gets it."""
    if record.kind == "small":
        return "AnnotSV judges only structural variants.", True
    if record.type not in TYPES:
        return "AnnotSV ranks only deletions and duplications.", False
    if record.contig not in CONTIGS:
        return "The rules that AnnotSV follows are for chr1 to chr22, chrX, and chrY.", False
    return None


def prepare():
    """AnnotSV leaves out records of a VCF file without a word. Of a BED file it reads each line, and it repeats the last column."""
    with open("given.bed", "w") as output:
        output.write("#Chrom\tStart\tEnd\tSV_type\tRecord\n")
        for record in records("integrated.vcf.gz"):
            if not why_not_given(record):
                output.write(f"{record.contig.removeprefix('chr')}\t{record.position}\t{record.end}\t{record.type}\t{record.id}\n")


def collect():
    version = re.match(r"AnnotSV ([0-9.]+)\n", Path("annotsv.log").read_text())[1]
    classes = classes_of("judged/result.tsv") if Path("judged/result.tsv").exists() else {}
    with AnnotationResult("annotsv", version, ["annotsv_annotations"], LIMITATIONS) as result:
        for record in records("integrated.vcf.gz"):
            if reason := why_not_given(record):
                result.not_given(record, *reason)
                continue
            row = classes.pop(record.id, None)
            if row is None:
                result.no_answer(record, "AnnotSV left it out of its result, and gives no reason.")
            elif row["ACMG_class"] == "NA":
                result.no_answer(record, "AnnotSV gives no class for it.")
            else:
                result.annotated(record, statements=[{"name": "acmg_class", "gene_name": None, "value": int(row["ACMG_class"]), "text": text_of(row)}])
    if classes:
        raise RuntimeError("AnnotSV has a record that it was not given")
    result.write()
    Path("versions.json").write_text(json.dumps({"annotsv": version}, indent=2) + "\n")


def classes_of(path):
    """The line of each record by its ID."""
    with open(path, newline="") as lines:
        rows = {row["Record"]: row for row in csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)}
    if rows and all(row["ACMG_class"] == "NA" for row in rows.values()):
        raise Refused("AnnotSV gave no class to any variant. A part of its annotations is missing.")
    return rows


def text_of(row):
    return f"AnnotSV puts it into class {row['ACMG_class']} of 5, with the score {row['AnnotSV_ranking_score']}: {row['AnnotSV_ranking_criteria']}"


run(main)
