"""Compare the variants of a sample with those of its parents. It writes family.json, origins.vcf.gz, new_variants.tsv, and joint_calls.tsv."""

import shutil
from importlib.metadata import version
from multiprocessing import Pool

TIERS = "PASS", "check", "mosaic"


def main(options):
    findings = read_document("child/findings.json")
    options["parents"] = read_parents(options["compared"])
    check = read_document("check.json") if options["compared"] else {"outcome": "fits", "segments": []}
    options["withheld"], options["sexes"] = check["outcome"] == "does_not_fit", findings["sex_chromosomes"]
    lengths = {}
    if options["compared"]:
        for role in ("child", *options["compared"]):
            for path in ("calls.vcf.gz", "callable.bed.gz", "unanswered.bed.gz"):
                refuse_incomplete(f"{role}/{path}")
        lengths = read_contigs("child/calls.vcf.gz")
    options["segments"] = [segment | {"id": f"segment_{number}"} for number, segment in enumerate(check["segments"], 1)]
    # The work is the same if the result is withheld, so not even the time of the job says so.
    with Pool(options["cores"]) as pool:
        found = pool.starmap(compare, [(options, contig, number) for number, contig in enumerate(lengths)], chunksize=1) if lengths else []
    counts = sum((counts for counts, _, _ in found), Counter())
    rows = sorted((row for _, rows, _ in found for row in rows), key=order)
    if options["compared"]:
        write_origins(options, lengths, len(found))
        write_table("new_variants.tsv", options["new_columns"], (row for row, _ in rows))
        write_table("joint_calls.tsv", options["joint_columns"], (joint_row(row, options) for _, _, joint in found if not options["withheld"] for row in joint))
        write_document("versions.json", {"htslib": pysam.version.__htslib_version__, "pysam": pysam.__version__, "edlib": version("edlib")})
    if not options["compared"]:
        state = "not_compared"
    else:
        state = "withheld" if options["withheld"] else "compared"
    write_document("family.json", {
        "schema_version": 1, "sample": options["sample"], "family": options["family"], "state": state, "text": f"{options['states'][state]}.",
        "parents": [parent_document(role, options, state) for role in PARENTS],
        "origins": [{"class": kind, "tier": tier, "origin": origin, "records": number} for (kind, tier, origin), number in sorted(counts.items())],
        "new_variants": {"groups": groups([row for row, _ in rows]), "expected": EXPECTED, "text": TOO_MANY},
        "segments": [segment_document(segment, lengths) for segment in options["segments"]] if state == "compared" else [],
        "findings": compare_findings(findings, options) if state == "compared" else [],
        "limitations": limitations(check["outcome"], options, state)})


def read_parents(compared):
    """What the run manifest says about each parent: the consent if this parent is compared, and otherwise the cause."""
    parents = json.loads(Path("parents.json").read_text())
    for role in PARENTS:
        says = parents.get(role)
        if role in compared:
            expected = isinstance(says, dict) and [*says] == ["secondary_findings"] and isinstance(says["secondary_findings"], bool)
        else:
            expected = says in [{"cause": cause} for cause in REASONS]
        if not expected:
            raise Refused("The file about the parents is not what this Task expects")
    return parents


def compare(options, contig, number):
    comparison = Comparison(options, contig)
    joint = comparison.run()
    return *write(comparison, number), joint


def write_origins(options, lengths, parts):
    header = ["##fileformat=VCFv4.2\n"]
    with decompressed("child/calls.vcf.gz", text=True) as lines:
        for line in lines:
            if not line.startswith("##"):
                break
            if line.startswith(("##FILTER=", "##contig=")):
                header.append(line)
    header += [f'##INFO=<ID={name},Number={number},Type={kind},Description="{text}">\n' for name, (number, kind, text) in options["info"].items()]
    with compressed("origins.vcf.gz") as output:
        output.writelines([*header, "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]) + "\n"])
        for number in range(parts):
            with open(f"origins.{number}.txt") as lines:
                shutil.copyfileobj(lines, output)
    subprocess.run(["tabix", "--preset", "vcf", "origins.vcf.gz"], check=True)


def write_table(path, columns, rows):
    with open(path, "w", newline="") as file:
        table = csv.writer(file, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, quotechar=None)
        table.writerow(columns)
        table.writerows([row[column] for column in columns] for row in rows)


def order(found):
    """The place of a line in new_variants.tsv. It is only an order, and removes nothing."""
    row, doubt = found
    return TIERS.index(row["tier"]), row["repeat"] == "yes", row["origin"] != "new", doubt


def groups(rows):
    found = Counter((row["kind"], row["origin"], row["tier"], row["repeat"] == "yes") for row in rows)
    return [{"kind": kind, "origin": origin, "tier": tier, "repeat": repeat, "records": number} for (kind, origin, tier, repeat), number in found.items()]


def joint_row(row, options):
    people = {"child": row["people"]["child"], **{role: row["people"].get(role, {}) for role in PARENTS}}
    return row | {"records": ",".join(row["records"]) or "."} | {
        f"{role}_{column}": values.get(name, ".") for role, values in people.items() for column, name in (("genotype", "genotype"), ("reads_with", "with"), ("reads_without", "without"))}


def parent_document(role, options, state):
    parent = options["parents"][role]
    compared = state == "compared" and "cause" not in parent
    return {"parent": role, "compared": compared,
            "reason": {"cause": parent["cause"], "text": REASONS[parent["cause"]].format(role)} if "cause" in parent and state != "withheld" else None,
            "consent": {"secondary_findings": parent["secondary_findings"]} if compared else None}


def segment_document(segment, lengths):
    chromosome, missing = segment["chromosome"], segment["missing"]
    share = float(f"{(segment['end'] - segment['start']) / lengths[chromosome]:.3g}")
    return {key: segment[key] for key in ("id", "chromosome", "start", "end", "missing", "kind")} | {
        "share_of_chromosome": share, "informative": segment["informative"], "not_shared": segment["not_shared"], "text": SEGMENTS[segment["kind"]].format(missing=missing, other=other_of(missing))}


def compare_findings(findings, options):
    """The findings of modules that are no variant, with what the same module says about the same locus of each parent."""
    states = {role: {(module["module"], locus["name"]): locus["state"] for module in read_document(f"{role}/findings.json")["modules"] for locus in module["loci"]} for role in options["compared"]}

    def answer(role, module, locus):
        if role not in states:
            return "not_compared"
        if role not in givers_of(locus, options["sexes"]):
            return "no_copy"
        return states[role].get((module["module"], locus["name"]), "not_assessed")

    return [{"finding": finding["id"]} | {role: answer(role, module, locus) for role in PARENTS}
            for module in findings["modules"] if module["module"] in options["modules"] for locus in module["loci"] for finding in locus["findings"] or [] if not finding["records"]]


def givers_of(locus, sexes):
    """The parents who give a copy of a locus. A module of chrM or chrX names its regions."""
    contigs = {region["chromosome"] for region in locus["regions"]}
    if contigs == {"chrM"} or contigs == {"chrX"} and sexes.count("X") == 1 and "Y" in sexes:
        return ["mother"]
    return ["father"] if contigs == {"chrY"} else [*PARENTS]


def limitations(outcome, options, state):
    if state == "not_compared":
        return [ALWAYS[0], "No parent was compared, so nobody can say which variants are new or inherited."]
    if state == "withheld":
        return [ALWAYS[0]]
    found = [*ALWAYS]
    if len(options["compared"]) == 1:
        found.append("Only one parent was compared. A variant that this parent does not have can be new, or come from the other parent.")
    if outcome == "not_checked":
        found.append("The pipeline could not check whether these samples belong together.")
    return found


REASONS = {
    "not_listed": "The family has no {} in the run manifest.",
    "closed": "The sample of the {} is closed in the run manifest, so it was not compared.",
    "stopped": "A quality gate stopped the sample of the {}, so it was not compared.",
}
SEGMENTS = {
    "one_parent": "The sample has two copies here, and both seem to be from the {other}. This is called uniparental disomy. It can matter in a region where only the copy of one parent is active, "
                  "and a harmful variant of the {other} can be on both copies.",
    "missing_copy": "The sample has only one copy here, and it seems to be from the {other}. The copy of the {missing} is missing.",
}
ALWAYS = [
    "Nothing here changes how sure a variant is. A variant that seems to be new is a candidate, and another method has to confirm it in the sample and in both parents.",
    "A parent can have a variant in a part of the cells, also in the germ cells alone. The reads can miss it, so another child can still get a variant that seems to be new.",
    "Few reads can miss a variant of a parent. The numbers of reads and the chance that it was missed are beside each candidate.",
    "The same wrong call in the sample and in a parent looks inherited.",
    "If a duplication was not found, or if both copies of a short part are from one parent, two variants with the same COPY can be on different copies.",
    "Two copies from one parent are seen only over a large part of a chromosome.",
    "The number of repeats and other findings of modules are only compared by whether the parent has a finding too. The length can differ much between a parent and a child.",
    "Whatever a report says about a parent needs the consent of that parent.",
]
EXPECTED = [
    {"kinds": ["snv"], "text": "A child has about 75 new single-base variants. The number grows with the age of the father.", "source": "Porubsky et al. 2025, https://doi.org/10.1038/s41586-025-08922-2"},
    {"kinds": ["indel"], "text": "A child has about 7 new small insertions and deletions outside of repeats, and about 65 changes in tandem repeats.",
     "source": "Porubsky et al. 2025, https://doi.org/10.1038/s41586-025-08922-2"},
    {"kinds": ["structural"], "text": "About one child in six has a new structural variant that short reads can find. Long reads find more, mostly in repeats.",
     "source": "Belyeu et al. 2021, https://doi.org/10.1016/j.ajhg.2021.02.012"},
]
TOO_MANY = ("Most of the others are errors of the reads or of the callers in the sample, or variants that the callers missed in a parent. No limit removes them, because nobody can tell them apart from real ones. "
            "The best candidates are first in the file.")

run(main)
