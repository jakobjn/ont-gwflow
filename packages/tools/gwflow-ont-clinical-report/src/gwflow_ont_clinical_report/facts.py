"""Collect what both documents say about the sample besides its variants: what was looked at, what was not, and with which versions.

The review record has the checksum of this collection, so the signatures cover it. The programs carry this text behind that of wording.py.
"""

import csv

# The results by their use. The names are those of the pipeline: a stage and an output.
CANDIDATES, RANKING, ANNOTATED = "annotation/candidates", "annotation/ranking", "annotation/variants"
FINDINGS, UNANSWERED, GENES = "integration/findings", "integration/unanswered", "integration/genes"
FAMILY, NEW_VARIANTS, JOINT_CALLS = "family/family", "family/new_variants", "family/joint_calls"


# Both programs read the callset by place. htslib takes the path of an index behind this mark, so it can have any name.
INDEXED = f"results/{ANNOTATED}##idx##results/{ANNOTATED}_tbi"


def read(name):
    return json.loads(Path("results", name).read_text(encoding="utf-8"))


def rows_of(name):
    """The lines of a table among the results, by the names of its columns."""
    with Path("results", name).open(encoding="utf-8", newline="") as lines:
        yield from csv.DictReader(lines, delimiter="\t")


def lines_at(places):
    """The header of the callset, and its records at some places. A place is a contig and a position."""
    with open("asked.bed", "w", encoding="utf-8") as output:
        output.writelines(f"{contig}\t{max(position - 1, 0)}\t{max(position, 1)}\n" for contig, position in places)
    return subprocess.run(["tabix", "--print-header", "--unique", "--regions", "asked.bed", INDEXED], capture_output=True, text=True, check=True).stdout.splitlines()


def gather(request, referral):
    findings, ranking = read(FINDINGS), read(RANKING)
    facts = {
        "schema_version": 1, "sample": request["sample"], "referral": referral,
        "quality": [summary(read(name)) for name in request["verdicts"]],
        "depth": depth(request), "karyotype": findings["karyotype"], "copies": findings["copies"], "callers_not_run": findings["callers_not_run"], "confirmation_rules": findings["confirmation_rules"],
        "modules": [about_module(module, request["titles"]) for module in findings["modules"]],
        "ranking": {name: ranking.get(name) for name in ("records", "candidates", "not_ranked", "tools", "databases", "hpo_terms", "gene_panel", "parents", "genes_not_found", "not_used")},
        "exons": exons(ranking["gene_panel"]),
        "limitations": {"callset": findings["limitations"], "ranking": ranking["limitations"]},
        "family": family(request["results"]),
        "versions": {name: read(name) for name in request["results"] if name.endswith("versions")},
    }
    return facts | {"unanswered": unanswered(unusual_chromosomes(facts))}


def summary(verdict):
    """What a reviewer has to know before reading any variant: every check of a gate that did not pass, and what the gate cannot see."""
    checks = [{name: check[name] for name in ("metric", "value", "outcome", "reason", "action")} for check in verdict["checks"] if check["outcome"] != "pass"]
    return {"gate": verdict["gate"], "outcome": verdict["outcome"], "not_passed": checks, "limitations": verdict["limitations"]}


def depth(request):
    """The mean depth, and whether a gate has a limit for it."""
    for verdict in map(read, request["verdicts"]):
        for judged, entries in (True, verdict["checks"]), (False, verdict["information"]):
            for entry in entries:
                if entry["metric"] == "mean_depth":
                    return {"value": entry["value"], "reason": entry["reason"], "judged": judged}
    return None


def exons(panel):
    """The share of the bases of the exons with an answer about small variants, for each gene of the panel. The share of the whole gene also counts the introns, where a gap matters less."""
    wanted = {gene["gene_id"] for gene in panel["genes"]} if panel else ()
    with Path("results", GENES).open(encoding="utf-8", newline="") as rows:
        return {row["gene_id"]: float(row["small_exon_share"]) for row in csv.DictReader(rows, delimiter="\t") if row["gene_id"] in wanted and row["small_exon_share"] != "."}


def about_module(module, titles):
    loci = [{name: locus[name] for name in ("name", "title", "genes", "regions", "state", "not_assessed")} | {"findings": len(locus["findings"] or [])} for locus in module["loci"]]
    return {"module": module["module"], "title": titles.get(module["module"], spaced(module["module"])), "limitations": module["limitations"], "loci": loci}


def family(results):
    """What the comparison with the parents says. A withheld one shows only its text, because the laboratory has to settle something about the samples first."""
    if FAMILY not in results:
        return None
    found = read(FAMILY)
    if found["state"] == "withheld":
        return {"state": "withheld", "text": found["text"]}
    return {name: found[name] for name in ("state", "text", "parents", "origins", "new_variants", "segments", "findings", "limitations")}


def unanswered(unusual):
    """For each question, the share of each contig without an answer, and the reasons. `texts_elsewhere` leaves out what is only said about an unusual chromosome.

    The places have an order within a contig, but they overlap, because a place can have several reasons. So the end of the last one is kept for each sum.
    """
    lengths, order = {}, []
    with decompressed(Path("results", ANNOTATED)) as lines:
        for line in lines:
            if not line.startswith("##"):
                break
            if contig := re.match("##contig=<ID=([^,>]+),length=([0-9]+)", line):
                lengths[contig[1]] = int(contig[2])
    sums, ends = {}, {}

    def count(key, contig, start, end):
        fresh = end - max(start, ends.get((key, contig), 0))
        if fresh > 0:
            sums[key, contig] = sums.get((key, contig), 0) + fresh
            ends[key, contig] = end

    texts = {}
    with decompressed(Path("results", UNANSWERED)) as lines:
        for line in lines:
            if line.startswith("#"):
                continue
            contig, start, end, question, reason, _, text = line.rstrip("\n").split("\t")
            start, end = int(start), int(end)
            count((question, None), contig, start, end)
            count((question, reason), contig, start, end)
            said = texts.setdefault((question, reason), {})
            said[text] = said.get(text, False) or contig not in unusual
    everywhere = sum(lengths.values())
    answers = {}
    for question, reason in dict.fromkeys(key for key, _ in sums):
        entry = answers.setdefault(question, {"share": 0, "contigs": {}, "reasons": []})
        bases = {contig: number for (key, contig), number in sums.items() if key == (question, reason)}
        if reason is None:
            entry["share"] = sum(bases.values()) / everywhere
            entry["contigs"] = {contig: bases[contig] / length for contig, length in lengths.items() if contig in bases}
        else:
            said = texts[question, reason]
            entry["reasons"].append({"reason": reason, "share": sum(bases.values()) / everywhere, "texts": if_few(said), "texts_elsewhere": if_few([text for text in said if said[text]]),
                                     "contigs": [contig for contig, number in bases.items() if number >= 0.999 * lengths.get(contig, number)]})
    return answers


def if_few(texts):
    """A reason can name each place. Then the sentences are too many to tell anything."""
    return [*texts] if len(texts) <= 3 else []


# The number of chromosomes. The patient can have refused a finding about it, so the reviewers decide on it as on every other one.

KARYOTYPE = "karyotype"  # The ID of the finding
USUAL = "46,XX", "46,XY"
# What a gate says about the number of a chromosome, and what follows from it
OF_CHROMOSOMES = re.compile("karyotype|chr([0-9]+|[xy])_.+")
ABOUT_KARYOTYPE = {"module": KARYOTYPE, "limitations": [
    "The depth of the reads shows how many copies of a chromosome there are, and not where they are. So a translocation can look like one more copy.",
    "If only a part of the cells has a change, the number is between two whole ones, or looks usual.",
]}
CONFIRM_KARYOTYPE = "Yes. The number comes from the depth of the reads alone, and a change can be in only a part of the cells."


def numbers_of_chromosomes(facts):
    return {entry["name"]: entry["copies"] for entry in facts["copies"] if re.fullmatch("chr([0-9]+|X|Y)", entry["name"])}


def unusual_chromosomes(facts):
    """The chromosomes with another number than usual, or with an unclear one. Empty if nobody could count any, because that is no finding."""
    numbers = numbers_of_chromosomes(facts)
    if facts["karyotype"] in USUAL or not any(numbers.values()):
        return set()
    sexes = {name: numbers.pop(name, None) for name in ("chrX", "chrY")}
    return {name for name, number in numbers.items() if number != 2} | ({*sexes} if (*sexes.values(),) not in ((2, 0), (1, 1)) else set())


def karyotype_finding(facts):
    """An unusual number of chromosomes, in the form of a finding of a module. None if it is usual."""
    if not (unusual := unusual_chromosomes(facts)):
        return None
    if facts["karyotype"] != "not_confident":
        summary = f"The depth of the reads fits the karyotype {facts['karyotype']}."
    else:
        numbers = numbers_of_chromosomes(facts)
        clear = [f"The sample has {plural(numbers[name], 'copy', 'copies')} of {name}." for name in numbers if name in unusual and numbers[name] is not None]
        why = [check["reason"] for gate in facts["quality"] for check in gate["not_passed"] if check["metric"] == KARYOTYPE and check["reason"]]
        summary = " ".join(["The depth of the reads does not fit a whole number of copies of each chromosome.", *why, *clear])
    return {"id": KARYOTYPE, "summary": summary, "regions": [], "confirm": [KARYOTYPE]}


# Sentences that both documents need


def clinvar_as_text(candidate, facts):
    """What ClinVar says about a candidate. A record that is not there says something only if ClinVar was used."""
    if candidate["clinvar"]:
        return [clinvar(found) for found in candidate["clinvar"]]
    if not any(database["name"] == "clinvar_vcf" and database["used"] for database in facts["ranking"]["databases"]):
        return "ClinVar was not used."
    if candidate["variant"]["class"] != "small":
        return "ClinVar has no record with the same sequence. It can have a large variant in another form, which nobody compared."
    return "ClinVar has no record of it."


def identity_as_text(facts):
    """What the gates say about the identity of the sample. A swapped sample makes everything else wrong, so nobody may have to search for this."""
    return [text for gate in facts["quality"] for text in gate["limitations"] if "identity" in text]


def depth_as_text(facts):
    """The mean depth, which decides how much can be missed."""
    found = facts["depth"]
    if found is None or found["value"] is None:
        return f"Nobody knows the mean depth of this sample. {(found or {}).get('reason') or ''}".strip()
    said = f"At each place of the genome there are {found['value']:.1f} reads on average (the mean depth)."
    return said if found["judged"] else f"{said} The fewer reads there are, the more can be missed. The laboratory has set no minimum, so nobody has judged whether these are enough."


def gene_gaps(gene, exon_share=None):
    """What is missing for a gene of the panel, as sentences."""
    for gap in gene["not_looked_at"]:
        why = listed([REASONS.get(name, spaced(name)) for name in gap["reasons"]], "or")
        of = f"{percent(1 - gap['answered_share'])} of the gene"
        if gap["question"] == "small" and exon_share is not None:
            of += ", all of it in introns," if exon_share == 1 else f", and {percent(1 - exon_share)} of its exons,"
        yield f"{of} could not be judged for {QUESTIONS[gap['question']]}{': ' if why else ''}{why}."


def panel_groups(facts):
    """The genes of the panel by how much of each was looked at: all, everything but parts of introns, only a part, and nothing."""
    panel = facts["ranking"]["gene_panel"]
    whole, introns, partly = [], [], []
    for gene in panel["genes"]:
        only_introns = all(gap["question"] == "small" for gap in gene["not_looked_at"]) and facts["exons"].get(gene["gene_id"]) == 1
        (whole if gene["looked_at"] else introns if only_introns else partly).append(gene)
    return whole, introns, partly, panel["genes_not_found"]


def panel_as_text(facts):
    """One paragraph about the gene panel of the referral. It is the first thing that says what no finding means."""
    asked, panel = facts["referral"]["gene_panel"], facts["ranking"]["gene_panel"]
    if not asked and not panel:
        return "The referral names no gene panel, so nobody can say whether the genes that matter for the question were looked at."
    if not panel or not panel["used"]:
        return f"Nobody checked the gene panel {panel['name'] if panel else asked} of the referral. {panel['problem'] if panel else ''}".strip()
    whole, introns, partly, missing = panel_groups(facts)
    said = []
    for genes, what, named in ((whole, "looked at from end to end", []), (introns, "looked at except for parts of introns", []),
                               (partly, "looked at only in part", [gene["gene_name"] for gene in partly]), (missing, "not looked at", missing)):
        if genes:
            # A reader has to know the genes with a gap at once, unless they are too many for a sentence.
            names = f" ({', '.join(named)})" if 0 < len(named) <= 5 else ""
            said.append(f"{len(genes):,} {'was' if len(genes) == 1 else 'were'} {what}{names}")
    number = len(panel["genes"]) + len(missing)
    return f"The gene panel {panel['name']} has {plural(number, 'gene')}: {listed(said)}."


def panel_table(section, facts, candidates=False):
    """The genes of the panel, with those first that were not looked at. `candidates` adds how many candidates each gene has."""
    if not (panel := facts["ranking"]["gene_panel"]) or not panel["used"]:
        return
    whole, introns, partly, missing = panel_groups(facts)

    def names(genes):
        return ", ".join(gene["gene_name"] + (f" ({plural(gene['candidates'], 'candidate')})" if candidates and gene["candidates"] else "") for gene in genes)

    if missing:
        add(section, "p", ("Not looked at at all, because the annotation of the genome does not have ", "them" if len(missing) > 1 else "it", ": ", ("strong", ", ".join(missing)), "."))
    if partly:
        add(section, "p", "Looked at only in part:")
        add_table(section, ["Gene", *(["Candidates"] if candidates else []), "Not looked at"], [
            [gene["gene_name"], *([gene["candidates"]] if candidates else []), " ".join(gene_gaps(gene, facts["exons"].get(gene["gene_id"])))] for gene in partly])
    if introns:
        add(section, "p", f"Looked at in every exon, but not in every intron: {names(introns)}.")
    if whole:
        add(section, "p", f"Looked at from end to end: {names(whole)}.")


def unanswered_contigs(facts, question):
    """The chromosomes that nobody judged for a question, with the reason of each. The other sequences of the reference are only counted."""
    for entry in facts["unanswered"].get(question, {"reasons": []})["reasons"]:
        if entry["reason"] != "no_copy" and entry["contigs"]:
            yield entry, [name for name in entry["contigs"] if CHROMOSOME.fullmatch(name)], sum(not CHROMOSOME.fullmatch(name) for name in entry["contigs"])


def not_judged_as_text(facts, short=False):
    """Sentences about chromosomes that no caller judged. A short one has only their names."""
    for question in ("small", "structural", "copy_number"):
        found = [*unanswered_contigs(facts, question)]
        if short:
            if names := list(dict.fromkeys(name for _, chromosomes, _ in found for name in chromosomes)):
                yield f"Nobody looked for {QUESTIONS[question]} on {listed(names)}."
            continue
        for entry, chromosomes, others in found:
            names = [*chromosomes, *([f"{plural(others, 'further sequence')} of the reference"] if others else [])]
            why = " ".join(map(sentence, entry["texts"])) or sentence(REASONS.get(entry["reason"], spaced(entry["reason"])))
            yield f"Nobody looked for {QUESTIONS[question]} on {listed(names)}. {why}"


def one_copy_as_text(facts):
    """What DeepVariant can miss where the sample has one copy of a chromosome. None if it has no such chromosome."""
    single = [entry["name"] for entry in facts["copies"] if entry["copies"] == 1 and entry["name"] in ("chrX", "chrY")]
    if not single:
        return None
    return (f"This sample has one copy of {listed(single)}. DeepVariant expects that every read there says the same. So it can miss a variant there that only some of the reads have, "
            "such as a variant in only a part of the cells.")


# What can fail to run: the word for one and for many, and what it tells
KINDS_OF_STEP = {
    "caller": ("caller", "callers", "large deletions and duplications that the read depth shows"),
    "analysis": ("special analysis", "special analyses", None),
    "tool": ("tool", "tools", "what a variant can do"),
}


def not_run(facts):
    """Every caller, special analysis, and tool that did not run: what it is, its name, and the reason."""
    for caller in facts["callers_not_run"]:
        yield "caller", caller["caller"], caller["reason"]
    for module in facts["modules"]:
        lost = [locus for locus in module["loci"] if locus["state"] == "not_assessed" and locus["not_assessed"]["cause"] != "always"]
        reasons = list(dict.fromkeys(locus["not_assessed"]["reason"] for locus in lost))
        if lost and len(lost) == len(module["loci"]) and len(reasons) == 1:
            yield "analysis", module["title"], reasons[0]
        else:
            yield from (("analysis", locus["title"], locus["not_assessed"]["reason"]) for locus in lost)
    for entry in facts["ranking"]["not_used"]:
        if entry["what"] == "tool":
            yield "tool", entry["name"], entry["text"]


def not_run_as_text(facts):
    """Every one that did not run, with its reason."""
    for kind, name, why in not_run(facts):
        what, _, task = KINDS_OF_STEP[kind]
        yield f"The {what} “{spaced(name)}”{f' ({task})' if task else ''} did not run. {why}"


def not_run_in_short(facts):
    """What did not run, or None if everything did. Many special analyses are only counted, because their names are long."""
    names = {}
    for kind, name, _ in not_run(facts):
        names.setdefault(kind, []).append(name)
    if not names:
        return None
    said = []
    for kind, ones in names.items():
        one, many = KINDS_OF_STEP[kind][:2]
        if kind == "analysis" and len(ones) > 2:
            said.append(f"{len(ones)} {many}")
        else:
            said.append(f"the {one if len(ones) == 1 else many} {listed(map(spaced, ones))}")
    return f"Not everything ran. Missing: {'; '.join(said)}."


def never_judged_as_text(facts):
    """The places that this pipeline cannot judge in any sample, once for each reason."""
    reasons = {}
    for module in facts["modules"]:
        for locus in module["loci"]:
            if locus["state"] == "not_assessed" and locus["not_assessed"]["cause"] == "always":
                titles, genes = reasons.setdefault(locus["not_assessed"]["reason"], ([], []))
                titles.append(locus["title"])
                genes += locus["genes"]
    for why, (titles, genes) in reasons.items():
        yield f"{'; '.join(titles)}: {why}" + (f" The genes there are {listed(genes)}." if genes else "")


def versions_as_rows(facts):
    """The version of every tool, as each Task wrote it, with the stages that used it."""
    used = {}
    for name, document in facts["versions"].items():
        for tool, version in flat(document):
            used.setdefault((tool, version), []).append(name.removesuffix("_versions").removesuffix("/versions"))
    for (tool, version), stages in sorted(used.items(), key=lambda item: item[0][0].lower()):
        yield tool, version, ", ".join(map(spaced, stages))


def flat(document, *names):
    if isinstance(document, dict):
        for name, value in document.items():
            yield from flat(value, *names, str(name))
    elif isinstance(document, list):
        for value in document:
            yield from flat(value, *names)
    else:
        yield " ".join(names), "not stated" if document is None else str(document)


LICENSES = {"unclear": "Nobody has settled whether its license allows clinical use", "forbidden": "Its license does not allow clinical use"}


def add_databases(section, facts):
    """Every database that was used, with its version and its license. The others are only named."""
    databases = facts["ranking"]["databases"]
    add(section, "h3", "Databases")
    add_table(section, ["Database", "Version", "For", "License"], [
        [spaced(entry["name"]), entry["version"] or "not known", spaced(entry["used_by"]), LICENSES.get(entry["clinical_use"], entry["clinical_use"]) or "The reference bundle names no problem"]
        for entry in databases if entry["used"]])
    if unused := [spaced(entry["name"]) for entry in databases if not entry["used"]]:
        add(section, "p", f"Not used: {listed(unused)}.")


def action_of(check):
    return " ".join(filter(None, [f"{sentence(spaced(check['metric']))[:-1]}: {'flagged' if check['outcome'] == 'flag' else 'not assessed'}.", check["reason"], check["action"]]))
