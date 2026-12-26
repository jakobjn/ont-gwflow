"""Collect what both documents say about the sample besides its variants: what was looked at, what was not, and with which versions.

The review record has the checksum of this collection, so the signatures cover it. The programs carry this text behind that of wording.py.
"""

import csv

# The results by their use. The names are those of the pipeline: a stage and an output.
CANDIDATES, RANKING, ANNOTATED = "annotation/candidates", "annotation/ranking", "annotation/variants"
FINDINGS, UNANSWERED, GENES = "integration/findings", "integration/unanswered", "integration/genes"
FAMILY, NEW_VARIANTS, JOINT_CALLS = "family/family", "family/new_variants", "family/joint_calls"


def read(name):
    return json.loads(Path("results", name).read_text(encoding="utf-8"))


def gather(request, referral):
    findings, ranking = read(FINDINGS), read(RANKING)
    return {
        "schema_version": 1, "sample": request["sample"], "referral": referral,
        "quality": [summary(read(name)) for name in request["verdicts"]],
        "karyotype": findings["karyotype"], "copies": findings["copies"], "callers_not_run": findings["callers_not_run"], "confirmation_rules": findings["confirmation_rules"],
        "modules": [about_module(module, request["titles"]) for module in findings["modules"]],
        "unanswered": unanswered(),
        "ranking": {name: ranking.get(name) for name in ("records", "candidates", "not_ranked", "tools", "databases", "hpo_terms", "gene_panel", "parents", "genes_not_found", "not_used")},
        "exons": exons(ranking["gene_panel"]),
        "limitations": {"callset": findings["limitations"], "ranking": ranking["limitations"]},
        "family": family(request["results"]),
        "versions": {name: read(name) for name in request["results"] if name.endswith("versions")},
    }


def summary(verdict):
    """What a reviewer has to know before reading any variant: every check of a gate that did not pass, and what the gate cannot see."""
    checks = [{name: check[name] for name in ("metric", "value", "outcome", "reason", "action")} for check in verdict["checks"] if check["outcome"] != "pass"]
    return {"gate": verdict["gate"], "outcome": verdict["outcome"], "not_passed": checks, "limitations": verdict["limitations"]}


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


def unanswered():
    """For each question, the share of each contig without an answer, and the reasons.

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
            texts.setdefault((question, reason), {}).setdefault(text, None)
    everywhere = sum(lengths.values())
    answers = {}
    for question, reason in dict.fromkeys(key for key, _ in sums):
        entry = answers.setdefault(question, {"share": 0, "contigs": {}, "reasons": []})
        bases = {contig: number for (key, contig), number in sums.items() if key == (question, reason)}
        if reason is None:
            entry["share"] = sum(bases.values()) / everywhere
            entry["contigs"] = {contig: bases[contig] / length for contig, length in lengths.items() if contig in bases}
        else:
            # A reason can name each place. Then the sentences are too many to tell anything.
            said = [*texts[question, reason]]
            entry["reasons"].append({"reason": reason, "share": sum(bases.values()) / everywhere, "texts": said if len(said) <= 3 else [],
                                     "contigs": [contig for contig, number in bases.items() if number >= 0.999 * lengths.get(contig, number)]})
    return answers


# Sentences that both documents need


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
    parts = [(whole, "were looked at from end to end", "was looked at from end to end"), (introns, "were looked at except for parts of introns", "was looked at except for parts of introns"),
             (partly, "were looked at only in part", "was looked at only in part"), (missing, "were not looked at", "was not looked at")]
    said = listed([f"{len(genes):,} {one if len(genes) == 1 else many}" for genes, many, one in parts if genes])
    return f"The gene panel {panel['name']} has {plural(sum(len(genes) for genes, *_ in parts), 'gene')}: {said}."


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


def not_run(facts):
    """Every caller, special analysis, and tool that did not run, as pairs of a name and a reason."""
    for caller in facts["callers_not_run"]:
        yield f"The caller {spaced(caller['caller'])} (large deletions and duplications)", caller["reason"]
    for module in facts["modules"]:
        lost = [locus for locus in module["loci"] if locus["state"] == "not_assessed" and locus["not_assessed"]["cause"] != "always"]
        whole = len(lost) == len(module["loci"])
        reasons = list(dict.fromkeys(locus["not_assessed"]["reason"] for locus in lost))
        if lost and whole and len(reasons) == 1:
            yield f"The special analysis “{module['title']}”", reasons[0]
        else:
            yield from ((f"The special analysis “{locus['title']}”", locus["not_assessed"]["reason"]) for locus in lost)
    for entry in facts["ranking"]["not_used"]:
        if entry["what"] == "tool":
            yield f"The tool {entry['name']} (what a variant can do)", entry["text"]


def never_judged(facts):
    """The places that this pipeline cannot judge in any sample, as pairs of a title and its genes."""
    for module in facts["modules"]:
        for locus in module["loci"]:
            if locus["state"] == "not_assessed" and locus["not_assessed"]["cause"] == "always":
                yield locus["title"], locus["genes"], locus["not_assessed"]["reason"]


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


def databases_as_rows(facts):
    for entry in facts["ranking"]["databases"]:
        license_text = LICENSES.get(entry["clinical_use"], entry["clinical_use"]) if entry["clinical_use"] else "The reference bundle names no problem"
        yield spaced(entry["name"]), entry["version"] or "none", "Used" if entry["used"] else f"Not used. {entry['note'] or ''}".strip(), spaced(entry["used_by"]), license_text


def action_of(check):
    return " ".join(filter(None, [f"{sentence(spaced(check['metric']))[:-1]}: {'flagged' if check['outcome'] == 'flag' else 'not assessed'}.", check["reason"], check["action"]]))
