"""Write the report on one sample, for the clinician who asked the question. It says only what two people signed, and what the results say about that.

The Task carries this text in its command, behind that of the other modules. Everything that people wrote comes from files: review.json names the signed record. Others can read arguments and job logs,
so no message shows a name or a finding.
"""

from decimal import ROUND_FLOOR, Decimal

# The outcomes of a check in a sample that gets a report. A check that was not assessed must never look like a passed one.
OUTCOMES = {"flag": "Flag", "not_assessed": "Not assessed", "pass": "Passed"}
AGAIN = "Review the sample again."
# What every report says about the number of chromosomes. It is always the same, so it tells nothing.
NUMBER_IN_REPORT = ("The depth of the reads also shows how many copies of each chromosome there are, and the reviewers saw the result. This report names it only if they report it as a finding. "
                    "If it does not, that says nothing about the number. Ask the laboratory if it matters.")
WITHHELD = "This sample could not be judged there. Ask the laboratory for the reason."
# The same in every report, because the number of copies of chrX and chrY can be a finding that the reviewers left out
ONE_COPY = ("Where a sample has only one copy of a chromosome, such as most men of chrX and chrY, DeepVariant expects that every read says the same. So it can miss a variant there that only some of the reads have, "
            "such as a variant in only a part of the cells.")
# What the comparison with the parents says to the reviewers only. The report shows every other limitation of it, also a new one.
FOR_REVIEWERS = {
    "Few reads can miss a variant of a parent. The numbers of reads and the chance that it was missed are beside each candidate.",
    "If a duplication was not found, or if both copies of a short part are from one parent, two variants with the same COPY can be on different copies.",
    "The number of repeats and other findings of modules are only compared by whether the parent has a finding too. The length can differ much between a parent and a child.",
    "Whatever a report says about a parent needs the consent of that parent.",
}


def main(request):
    review = json.loads(Path("review.json").read_text())
    stated = review["identity"]
    content = Path(review["files"]["record"]).read_bytes()
    if hashlib.sha256(content).hexdigest() != stated["record_sha256"]:
        raise Refused("The review record changed after this report was planned. Run gwflow again, which checks the new record.")
    record = json.loads(content)
    check_results(record, json.loads(Path("unsigned.json").read_text()), request["results"])
    facts_text = Path("facts.json").read_bytes()
    if hashlib.sha256(facts_text).hexdigest() != record["page"]["facts"]:
        raise Refused(f"The file facts.json is not the one that the reviewers saw. {AGAIN}")
    verdicts = [read(name) for name in request["verdicts"]]
    if any(judged["outcome"] not in OUTCOMES for verdict in verdicts for judged in (verdict, *verdict["checks"])):
        raise Refused("A quality gate stopped this sample, so it gets no report.")
    # The pipeline checks these two before it plans a report. They are so important that nobody can go around them.
    if not record["conclusion"] or len({signature["staff_id"] for signature in record["signatures"]}) < 2:
        raise Refused("The review record needs a conclusion, and the signatures of two people.")
    if number := open_decisions(record):
        raise Refused(f"The review record lacks {plural(number, 'decision')}. The review page lists what needs one.")
    if not record["page"]["secondary_findings"] and any(entry["decision"] == "report" and not entry["about_question"] for entry in (*record["variants"], *record["findings"])):
        # Other users can read the job log, so it does not say what the patient agreed to. The pipeline tells the operator.
        raise Refused("The review record reports something that the run manifest does not allow.")
    facts = json.loads(facts_text)
    items = [*reported_variants(record), *reported_findings(record, facts)]
    candidates = {candidate["id"]: candidate for candidate in candidates_of({item.name for item in items})}
    for item in items:
        item.candidate = candidates.get(item.name)
    ReportPage(request, record, stated, facts, verdicts, items).write()
    write_versions()


def open_decisions(record):
    """How many entries that need a decision have none, or were left out without a reason."""
    decided = {entry["id"] for entry in (*record["variants"], *record["findings"]) if entry["decision"] == "report" or entry["comment"].strip()}
    return len({*record["page"]["must_decide"]} - decided)


def check_results(record, unsigned, names):
    """The signatures count only for the results that the reviewers saw. Compare them with the current ones, and with the files at hand."""
    signed, current = record["results"], dict(unsigned["results"])
    for name in names:
        with Path("results", name).open("rb") as stream:
            current[name] = hashlib.file_digest(stream, "sha256").hexdigest()
    if changed := sorted(name for name in signed.keys() | current.keys() if signed.get(name) != current.get(name)):
        raise Refused(f"The review record was signed for other results. These are not the ones that were reviewed: {', '.join(changed)}. {AGAIN}")
    for name in ("quality", "page"):
        if record[name] != unsigned[name]:
            raise Refused(f"The part `{name}` of the review record is not what the pipeline wrote. {AGAIN}")
    if any(record[field] != unsigned[field] for field in ("sample", "runs", "release")):
        raise Refused(f"The review record was signed for another sample, other sequencing runs, or another release. {AGAIN}")


# What a report does not say


def without_chromosomes(facts):
    """The facts without what would show an unusual number of chromosomes. A place that nobody judged because of it is still there, but without the reason."""
    unusual = unusual_chromosomes(facts)

    def told(locus):
        if locus["state"] == "not_assessed" and locus["not_assessed"]["cause"] == "gate_failed" and unusual & {region["chromosome"] for region in locus["regions"]}:
            return locus | {"not_assessed": locus["not_assessed"] | {"reason": WITHHELD}}
        return locus

    return facts | {
        "modules": [module | {"loci": [*map(told, module["loci"])]} for module in facts["modules"]],
        "unanswered": {question: entry | {"reasons": [one | {"texts": one["texts_elsewhere"]} for one in entry["reasons"]]} for question, entry in facts["unanswered"].items()}}


def pair_by_reads(pair, other, gene, weakest_link):
    """Two variants in one gene, with nothing that only the parents tell. It sounds the same whether or not the parents know more."""
    start = f"{gene} also has another variant: {other}."
    if pair.get("reads_say") in (None, "unknown") or pair["phase"] != pair["reads_say"]:
        return f"{start} The reads alone do not settle whether the two are on the same copy or on different ones. Ask the laboratory if it matters."
    return f"{start} The two are {STATE_OF_PAIR[pair['phase']]}. The reads say so. {link_as_text(weakest_link)}"


# The classes of the acceptance record

CLASS_TITLES = {
    "snv": "Changes of a single base", "indel": "Small insertions and deletions, of fewer than 50 bases", "deletion": "Deletions of 50 bases or more", "insertion": "Insertions of 50 bases or more",
    "duplication": "Duplications", "inversion": "Inversions", "translocation": "Junctions of two places, such as translocations", "copy_number": "Large deletions and duplications that only the read depth shows",
    "mosaic": "Variants in only a part of the cells", "mitochondrial": "Variants of the mitochondria", "repeat_expansion": "Lengths of repeats",
}
BY_TYPE = {"DEL": "deletion", "INS": "insertion", "DUP": "duplication", "INV": "inversion", "BND": "translocation"}


def class_of(variant):
    """The key of the class in the acceptance record to which a variant belongs."""
    if variant["contig"] in ("chrM", "MT", "M"):
        return "mitochondrial"
    if variant["zygosity"] == "mosaic" or "MOSAIC" in variant["tier"]:
        return "mosaic"
    if variant["class"] == "copy_number":
        return "copy_number"
    if variant["class"] == "structural":
        return BY_TYPE.get(variant["type"], "structural")
    return "snv" if variant["reference"] and variant["alternative"] and len(variant["reference"]) == len(variant["alternative"]) == 1 else "indel"


def class_of_finding(finding):
    return "repeat_expansion" if finding["module"] == "repeats" else finding["module"]


# What the scores behind a claim cover

OF_TYPE = {"DEL": "deletion", "DUP": "duplication"}


def chromosomes_as_text(names):
    """Chromosomes as in "chr1 to chr22 and chrX". Of three or more in a row, only the first and the last are named."""
    rows = []
    for name in names:
        number = int(name[3:]) if re.fullmatch("chr[0-9]+", name) else None
        if rows and number and rows[-1][-1][1] == number - 1:
            rows[-1].append((name, number))
        else:
            rows.append([(name, number)])
    return listed(text for row in rows for text in ([f"{row[0][0]} to {row[-1][0]}"] if len(row) > 2 else [name for name, _ in row]))


def lengths_as_text(scope):
    return f"from {scope['shortest']:,} {f'to {scope["longest"]:,} ' if scope['longest'] else ''}bases"


def outside(variant, scope):
    """What was measured, and why it does not cover a signed variant, or None. Nobody compares a variant with the regions."""
    places = [variant["chromosome"], *([variant["mate"]["chromosome"]] if variant["mate"] else [])]
    if elsewhere := [chromosome for chromosome in places if chromosome not in scope["chromosomes"]]:
        return f"on {chromosomes_as_text(scope['chromosomes'])}, and this variant is on {elsewhere[0]}"
    if {variant["type"], scope["type"]} == {*OF_TYPE}:
        return f"for {OF_TYPE[scope['type']]}s, and this variant is a {OF_TYPE[variant['type']]}"
    if scope["shortest"]:
        length = variant["length"]
        if length is None:
            return f"with lengths {lengths_as_text(scope)}, and nobody knows the length of this variant"
        if length < scope["shortest"] or scope["longest"] and length > scope["longest"]:
            return f"with lengths {lengths_as_text(scope)}, and this variant has {length:,}"
    return None


def class_title(key):
    return "The number of chromosomes" if key == "karyotype" else CLASS_TITLES.get(key, f"Findings of {spaced(key)}")


# What the results say about the signed entries


def places_of(regions):
    """Where a finding is. A finding can have many places, and then the first ones are enough for a heading."""
    said = [f"{region['chromosome']}:{region['start'] + 1:,}" + (f"-{region['end']:,}" if region["end"] > region["start"] + 1 else "") for region in regions]
    return listed(said[:2]) + (f", and {plural(len(said) - 2, 'more place')}" if len(said) > 2 else "")


class Item:
    """One reported variant or finding: what was signed, and what the results say."""

    def __init__(self, signed, **known):
        self.signed, self.name, self.candidate = signed, signed["id"], None
        self.variant, self.fields, self.rules, self.twins, self.finding, self.locus, self.module = (known.get(name) for name in ("variant", "fields", "rules", "twins", "finding", "locus", "module"))

    @property
    def class_key(self):
        return class_of(self.variant) if self.variant else class_of_finding({"module": self.module["module"]})

    @property
    def sure(self):
        """A finding has no tier, so nothing here says that it is not sure."""
        return self.variant is None or self.variant["tier"] == "PASS"


def reported_variants(record):
    """What the callset says about each variant that the reviewers decided on. So the report does not rest on what somebody typed."""
    if not record["variants"]:
        return
    rules, found, at = {}, {}, {}
    for line in lines_at((entry["chromosome"], entry["position"]) for entry in record["variants"]):
        if line.startswith("#"):
            if rule := re.fullmatch('##CONFIRM=<ID=([^,]+),Description="(.*)">', line):
                rules[rule[1]] = rule[2]
            continue
        one = Record(line)
        found[one.id] = one
        at.setdefault((one.contig, one.position, one.ref, one.alt), []).append(one.id)
    for number, entry in enumerate(record["variants"], start=1):
        if entry["id"] not in found:
            raise Refused(f"Variant {number} of the review record is not in the callset of this sample. Copy its entry from the review page again.")
        one = found[entry["id"]]
        variant = variant_of(one)
        stated = entry_of(one.id, variant)
        if other := [name for name in stated if stated[name] != entry[name]]:
            raise Refused(f"Variant {number} of the review record differs from the callset in {', '.join(other)}. Copy its entry from the review page again.")
        if entry["decision"] == "report":
            yield Item(entry, variant=variant, fields=one.info, rules=rules, twins=[name for name in at[one.contig, one.position, one.ref, one.alt] if name != one.id])


def reported_findings(record, facts):
    if not record["findings"]:
        return
    document = read(FINDINGS)
    rules = {rule["name"]: rule["reason"] for rule in document["confirmation_rules"]} | {KARYOTYPE: CONFIRM_KARYOTYPE}
    known = {finding["id"]: (module, locus, finding) for module in document["modules"] for locus in module["loci"] for finding in locus["findings"] or []}
    if chromosomes := karyotype_finding(facts):
        known[KARYOTYPE] = ABOUT_KARYOTYPE, {"title": "Number of chromosomes", "genes": []}, chromosomes
    for number, entry in enumerate(record["findings"], start=1):
        if entry["id"] not in known:
            raise Refused(f"Finding {number} of the review record is not a finding of this sample. Copy its entry from the review page again.")
        module, locus, finding = known[entry["id"]]
        if finding["summary"] != entry["summary"]:
            raise Refused(f"Finding {number} of the review record has another summary than the results. Copy its entry from the review page again.")
        if entry["decision"] == "report":
            yield Item(entry, finding=finding, locus=locus, module=module, rules=rules)


def candidates_of(names):
    """The lines of the ranked candidates for these IDs. A variant that the reviewers took from the callset has none."""
    if names:
        with Path("results", CANDIDATES).open(encoding="utf-8") as lines:
            for line in lines:
                candidate = json.loads(line)
                if candidate["id"] in names:
                    yield candidate


def write_versions():
    text = subprocess.run(["tabix", "--version"], capture_output=True, text=True, check=True).stdout.split()
    Path("versions.json").write_text(json.dumps({"python": sys.version.split()[0], "htslib": text[2]}, indent=2) + "\n")


# The report


class ReportPage:
    def __init__(self, request, record, stated, facts, verdicts, items):
        self.request, self.record, self.stated, self.items = request, record, stated, items
        self.facts = facts if any(item.name == KARYOTYPE for item in items) else without_chromosomes(facts)
        self.verdicts = [verdict | {part: [entry for entry in verdict[part] if not OF_CHROMOSOMES.fullmatch(entry["metric"])] for part in ("checks", "information")} for verdict in verdicts]
        self.classes = {entry.get("key"): entry for entry in (request["acceptance"] or {"classes": []})["classes"]}
        self.reported = {item.name: item for item in items}
        self.always = self.rules_for_all()
        signed_on = max(signature["signed_on"] for signature in record["signatures"])
        self.page = Page(f"Report on sample {stated['sample_id']}", [f"Genome sequencing with long reads. Signed on {signed_on}."], *self.mark())

    def write(self):
        self.answer()
        self.found()
        self.limits()
        self.quality()
        self.origin()
        self.review()
        Path("report.html").write_text(self.page.html(), encoding="utf-8")

    def validated(self, key):
        return bool(self.classes.get(key, {}).get("claimable"))

    def not_measured(self, item):
        """Why the claim for the class of a variant is not about this one, or None."""
        entry = self.classes.get(item.class_key)
        return outside(item.signed, entry["scope"]) if entry and entry["claimable"] and entry["scope"] and item.variant else None

    def mark(self):
        """The mark of an accepted release also names the variants of this report that nobody measured the pipeline on."""
        mark, why = mark_of(self.request)
        if not (number := sum(self.not_measured(item) is not None for item in self.items)):
            return mark, why
        named = f"{plural(number, 'variant')} in this report"
        return (f"{mark}; {named}" if mark else f"{MARK}: {named}"), " ".join(filter(None, [why, "The section on what was found says what the validation did not cover."]))

    def scope_as_text(self, scope):
        """What a claim is about, in full."""
        stratum = "" if scope["stratum"] == "all" else f" of {spaced(scope['stratum'])}"
        kind = f"{OF_TYPE.get(scope['type'], 'variant')}s {lengths_as_text(scope)}, " if scope["shortest"] else ""
        return f"{kind}on {chromosomes_as_text(scope['chromosomes'])}, in the regions{stratum} where the truth of {scope['genome']} is certain"

    # The first page

    def answer(self):
        section, facts = self.page.section("Question and answer"), self.facts
        terms = [f"{term['name'] or 'unknown term'} ({term['given']})" for term in facts["ranking"]["hpo_terms"]]
        add_fields(section, [("Symptoms in the referral", listed(terms) if terms else "The referral has none."), ("Gene panel", facts["referral"]["gene_panel"] or "The referral names none."),
                             ("Sample", facts["referral"].get("specimen_type"))])
        box = add(section, "div", class_="answer")
        for paragraph in self.record["conclusion"]:
            add(box, "p", paragraph)
        add(section, "h3", "What this report has")
        if self.items:
            add_list(section, [f"{self.title(item)}{'' if item.sure else ' (not sure, see below)'}" for item in self.items], "ol")
        else:
            add(section, "p", "The two reviewers report no variant and no other finding.")
        add(section, "h3", "What it means that nothing else is here" if self.items else "What it means that nothing is here")
        add(section, "p", "It does not mean that there is nothing else." if self.items else "It does not mean that there is nothing.", class_="strong")
        items = [panel_as_text(facts), self.validation_as_text(), *identity_as_text(facts), depth_as_text(facts)]
        if missing := not_run_in_short(facts):
            items.append(missing)
        items += not_judged_as_text(facts, short=True)
        if flagged := [spaced(check["metric"]) for verdict in self.verdicts for check in verdict["checks"] if check["outcome"] != "pass"]:
            items.append(f"The quality of the sample has open points: {listed(flagged)}. See the section on quality.")
        items.append("The reviewers can have seen things that they do not report here. Ask the laboratory about findings that have nothing to do with the question.")
        add_list(section, items)
        add(section, "p", "The section on what was not looked at has the details and the reasons.", class_="note")

    def validation_as_text(self):
        if not self.request["acceptance"]:
            return f"The laboratory has not validated how well this release finds any kind of variant. {self.request['not_accepted']}"
        good = [entry["title"] + scope_in_short(entry["scope"]) for entry in self.classes.values() if entry["claimable"]]
        return f"The laboratory validated this release for: {'; '.join(good)}. Nobody knows how well it finds any other kind of variant."

    # What was found

    def title(self, item):
        if item.finding:
            return ", ".join(filter(None, [item.locus["title"], places_of(item.finding["regions"])]))
        if item.candidate:
            entry = entry_of(item.name, item.variant)
            return f"{title(item.candidate)}, {place(entry)}"
        return f"{change(item.signed)}, {place(item.signed)}"

    def found(self):
        section = self.page.section("What was found")
        if not self.items:
            add(section, "p", "The two reviewers report no variant and no other finding.")
            return
        if self.always:
            add(section, "p", f"Another method has to confirm everything here before anyone acts on it. {' '.join(self.always.values())} So each finding can be wrong, also one that is marked PASS.", class_="strong")
        elif not self.request["acceptance"]:
            add(section, "p", "The laboratory has not validated any kind of variant yet. So each finding can be wrong, also one that is marked PASS.", class_="strong")
        for item in self.items:
            card = add(section, "div", class_="item")
            add(card, "h3", self.title(item))
            add(card, "p", item.signed["comment"], class_="answer")
            add_fields(card, self.about_variant(item) if item.variant else self.about_finding(item))
        if any(item.variant for item in self.items):
            add(section, "p", "PASS means that at least two independent kinds of evidence show the variant, and that nothing speaks against it. “Not sure (check)” means that a reason speaks against it. "
                              "A frequency is how often a database has the variant. A variant that no database has is not known to be rare.", class_="note")
        self.about_parents(section)

    def about_parents(self, section):
        """What the comparison with the parents can and cannot tell, once for all entries. An entry without a word about the parents must not tell anything by that."""
        if not (compared := self.record["page"]["parents"]):
            return
        add(section, "h3", "The parents")
        whom = "both parents" if len(compared) == 2 else PARENTS[compared[0]]
        add(section, "p", f"The sample was compared with {whom}. Where an entry says nothing about the parents, ask the laboratory.")
        if any(item.signed["name_parents"] for item in self.items):
            add_list(section, [text for text in self.facts["family"]["limitations"] if text not in FOR_REVIEWERS])

    def rules_for_all(self):
        """The rules of the laboratory that apply to every variant, so that the report does not repeat them at each one."""
        records, findings = self.facts["ranking"]["records"], sum(locus["findings"] for module in self.facts["modules"] for locus in module["loci"])
        return {rule["name"]: rule["reason"] for rule in self.facts["confirmation_rules"] if records and (rule["records"], rule["findings"]) == (records, findings)}

    def about_variant(self, item):
        candidate, variant = item.candidate, item.variant
        gene = main_gene(candidate) if candidate else None
        others = [other["gene_name"] for other in candidate["genes"] if other is not gene] if candidate else []
        effects = gene["transcripts"] if gene else []
        yield "About the question", self.beside(item)
        yield "Position", f"{place(item.signed)}. {change(item.signed)}."
        yield "Gene", gene and gene["gene_name"] + (f". It also touches {listed(others[:10])}{' and others' if len(others) > 10 else ''}." if others else "")
        yield "Names", [names_of(effect) for effect in effects if effect["hgvsc"]]
        yield "Effect", [f"{effect_as_text(effect)[:-1]}, by the annotation of {effect['transcript_id']}." for effect in effects] or "The annotation says nothing about its effect."
        yield "Copies", sentence(copies(variant))
        yield "Is it sure?", [confidence(variant), self.class_as_text(item)]
        yield "Confirm with another method", [*self.to_confirm(item, variant["confirm"], variant["why_check"])]
        yield "Inheritance", gene and gene["inheritance"] and f"Known diseases of {gene['gene_name']}: {listed(gene['inheritance'])}."
        if candidate:
            yield "ClinVar", clinvar_as_text(candidate, self.facts)
            yield "Frequency", [f"{database_name(one['database'])}: {frequency(one)}" for one in candidate["frequencies"] if one["state"] != "not_used"] or "No database of frequencies was used."
        yield "Second variant in the gene", self.second_variant(item)
        yield "Same variant twice", "The callset has this variant a second time, as one that only a part of the cells has. It is the same variant." if item.twins else None
        yield "Parents", self.parents_of(item)

    def beside(self, item):
        return None if item.signed["about_question"] else "No. It was found beside the question of the referral, and the patient has agreed to get such findings."

    def to_confirm(self, item, names, doubts=()):
        """Why another method has to confirm it, without what the start of the section or the row above says already."""
        for name in names:
            if name in self.always or name == "check" and doubts and self.always:
                continue
            yield "Yes, because it is not sure." if name == "check" and doubts else item.rules.get(name, spaced(name))

    def class_as_text(self, item):
        """Whether the laboratory validated this kind of variant. Without an acceptance record, the start of the section says it once for all."""
        if not self.request["acceptance"]:
            return ""
        key = item.class_key
        if not self.validated(key):
            return f"Not validated: the laboratory has not shown how well it finds this kind ({class_title(key).lower()})."
        title, scope = (self.classes[key][name] for name in ("title", "scope"))
        if reason := self.not_measured(item):
            return f"Not validated: the laboratory measured this kind ({title}) only {reason}."
        if not item.sure:
            return f"Outside of the validation: this kind was validated ({title}), but a call that is not sure does not count as validated."
        claim = f"The laboratory validated this kind: {title}."
        if not scope:
            return claim
        depth = next(campaign["depth"] for campaign in self.request["acceptance"]["campaigns"]
                     if campaign["sha256"] == scope["campaign_sha256"] and campaign["genome"] == scope["genome"])
        return f"{claim} It was measured only {self.scope_as_text(scope)}, at a depth of {depth:g}. Nobody checked whether this variant is in such a region."

    def second_variant(self, item):
        lines = [f"{name} also has {self.title(other)}, which is in this report too. Nobody compared the two, so nobody knows whether they are on the same copy." for name, other in self.not_compared(item)]
        for gene in item.candidate["genes"] if item.candidate else ():
            for pair in gene["partners"]:
                if other := self.reported.get(pair["id"]):
                    lines.append(self.pair(pair, item, other, gene))
            lines += [f"{self.title(self.reported[pair['id']])} changes the same three bases of the code. The annotation judged each of the two alone, and together they can have another effect."
                      for pair in gene["same_codon"] if pair["id"] in self.reported]
            if gene["one_hit"]:
                alone = not any(gene["gene_name"] in self.genes_of(other) for other in self.items if other is not item)
                lines.append(" ".join([f"Diseases of {gene['gene_name']} need a change of both copies{', and only this one was found' if alone else ''}. That is a reason to look further, and no result.", *self.gaps_of(gene)]))
        return lines

    def genes_of(self, item):
        """The names of the genes of a reported variant or finding. The callset names them also for a variant that is no candidate."""
        if item.candidate:
            return [gene["gene_name"] for gene in item.candidate["genes"]]
        return item.locus["genes"] if item.finding else [name for name in item.fields.get("GENE", "").split(",") if name]

    def not_compared(self, item):
        """The other reported variants in a gene of this one that the ranking did not pair with it: it had left one of them out as frequent, or a reviewer took it from the callset."""
        genes = {gene["gene_name"]: gene for gene in item.candidate["genes"]} if item.candidate else {}
        for name in self.genes_of(item):
            for other in self.items:
                if other is item or not other.variant or other.name in item.variant["same_event"] or name not in self.genes_of(other):
                    continue
                if not (item.candidate and other.candidate) or other.name in genes[name]["partners_left_out"]:
                    yield name, other

    def pair(self, pair, item, other, gene):
        """Two reported variants in one gene. What the parents say is about both of them, so the reviewers have to allow it for both."""
        allowed = item.signed["name_parents"] and other.signed["name_parents"]
        write = pair_as_text if allowed or not self.record["page"]["parents"] else pair_by_reads
        return write(pair, self.title(other), gene["gene_name"], (gene["looked_at"] or {}).get("phase_weakest_link"))

    def gaps_of(self, gene):
        looked_at = gene["looked_at"]
        if looked_at is None:
            yield "Nobody knows whether the whole gene was looked at."
        elif lost := [QUESTIONS[name] for name in ("small", "structural", "copy_number") if looked_at[name] != "yes"]:
            yield f"Not every part of the gene could be judged for {listed(lost)}."

    def parents_of(self, item):
        parents = item.candidate and item.candidate.get("parents")
        if not item.signed["name_parents"]:
            return None
        if not parents:
            return "The comparison with the parents says nothing about it."
        return [sentence(ORIGINS.get(parents["origin"], spaced(parents["origin"]))), *parent_answers(parents)]

    def about_finding(self, item):
        finding = item.finding
        yield "About the question", self.beside(item)
        yield "Found", finding["summary"]
        yield "Gene", listed(item.locus["genes"])
        yield "By", "The depth of the reads" if item.name == KARYOTYPE else self.module_title(item.module["module"])
        yield "Is it sure?", self.class_as_text(item)
        yield "Confirm with another method", [*self.to_confirm(item, finding["confirm"])]
        yield "What this analysis cannot tell", item.module["limitations"]
        yield "Parents", (finding_of_parents(self.facts, item.name) or "The comparison with the parents says nothing about it.") if item.signed["name_parents"] else None

    def module_title(self, name):
        return next((module["title"] for module in self.facts["modules"] if module["module"] == name), spaced(name))

    # What was not looked at

    def limits(self):
        section, facts = self.page.section("What was not looked at, and what can be missed"), self.facts
        add(section, "h3", "Genes of the panel")
        add(section, "p", panel_as_text(facts))
        panel_table(section, facts)
        add(section, "h3", "Kinds of variants")
        add_table(section, ["Kind", "Looked for in this sample", "Validated by the laboratory"], [*self.kinds()])
        if self.classes:
            add(section, "p", "The percentages are one-sided 95% lower bounds. The section on how the results were made has the numbers.", class_="note")
        add(section, "h3", "Special analyses of single places")
        add(section, "p", "The usual methods are not enough for these places or questions. “Done” means that somebody looked, and not that the result is normal. The report has a finding only if the reviewers report it.")
        add_table(section, ["Analysis", "In this sample"], [[module["title"], self.state_of(module)] for module in facts["modules"] if not self.never(module)])
        add(section, "h3", "Places and questions without an answer")
        items = [*not_judged_as_text(facts), ONE_COPY, *not_run_as_text(facts)]
        # What is known about a parent who was not compared, such as a closed sample, is not for this report.
        items += [entry["text"] for entry in facts["ranking"]["not_used"] if entry["what"] not in ("tool", "parents")]
        if not self.record["page"]["parents"]:
            items.append(facts["family"]["text"] if (facts["family"] or {}).get("state") == "withheld" else "This report cannot say whether a variant is new or inherited, because it has no comparison with the parents.")
        items += never_judged_as_text(facts)
        checks = [check for verdict in self.verdicts for check in verdict["checks"]]
        items += [f"The check of {spaced(check['metric'])} was not assessed. {check['reason']}" for check in checks if check["outcome"] == "not_assessed"]
        add_list(section, dict.fromkeys(items))
        add(section, "h3", "What this test can never tell")
        add_list(section, facts["limitations"]["callset"])
        add(section, "p", "The section on quality says what the checks of the sample cannot tell.", class_="note")

    def never(self, module):
        return all(locus["state"] == "not_assessed" and locus["not_assessed"]["cause"] == "always" for locus in module["loci"])

    def state_of(self, module):
        lost = [locus for locus in module["loci"] if locus["state"] == "not_assessed"]
        judged = len(module["loci"]) - len(lost)
        reasons = " ".join(dict.fromkeys(sentence(locus["not_assessed"]["reason"]) for locus in lost))
        if not judged:
            return f"Not done. {reasons}"
        genes = list(dict.fromkeys(gene for locus in module["loci"] if locus not in lost for gene in locus["genes"]))
        about = f" for {', '.join(genes)}" if genes else ""
        return f"Done{about}." + (f" Not judged: {', '.join(locus['title'] for locus in lost)}. {reasons}" if lost else "")

    def kinds(self):
        """Every kind of variant, whether it was looked for, and whether the laboratory validated it."""
        shares = {question: 1 - entry["share"] for question, entry in self.facts["unanswered"].items()}

        def answered(question):
            return f"{percent(shares[question])} of the genome" if question in shares else "Everywhere"

        repeats = next((module for module in self.facts["modules"] if module["module"] == "repeats"), None)
        mitochondria = [1 - share for name, share in self.facts["unanswered"].get("small", {"contigs": {}})["contigs"].items() if name in ("chrM", "MT")]
        looked = dict.fromkeys(("snv", "indel"), answered("small")) | dict.fromkeys(("deletion", "insertion", "duplication", "inversion", "translocation"), answered("structural")) | {
            "copy_number": answered("copy_number"), "mosaic": "By one caller only, so none of them is sure", "mitochondrial": f"{percent(mitochondria[0])} of the mitochondrial genome" if mitochondria else "Everywhere",
            "repeat_expansion": self.state_of(repeats) if repeats else "No"}
        others = [key for key in self.classes if key not in CLASS_TITLES]
        for key in (*CLASS_TITLES, *others):
            entry = self.classes.get(key)
            name = entry["title"] if entry else CLASS_TITLES[key]
            yield name, looked.get(key, "Not stated"), self.validation_of(entry)

    def validation_of(self, entry):
        if not self.classes:
            return "No"
        if not entry:
            return "No. The acceptance record does not have this kind."
        if entry["claimable"]:
            return f"Yes{scope_in_short(entry['scope'])}. Found: {performance(entry['sensitivity'])}"
        reasons = [measure["reason"] for measure in (entry["sensitivity"], entry["precision"]) if measure and measure["reason"]]
        return " ".join(["No.", *reasons])

    # Quality, origin, and review

    def quality(self):
        section = self.page.section("Quality of the sample")
        for verdict in self.verdicts:
            add(section, "h3", f"Checks after the {spaced(verdict['gate'])}")
            open_checks = [check for check in verdict["checks"] if check["outcome"] != "pass"]
            add(section, "p", "The sample is flagged: the first checks in this table did not pass, or could not be made. Read the results with that in mind." if open_checks else "Every check here passed.")
            checks = open_checks + [check for check in verdict["checks"] if check["outcome"] == "pass"]
            add_table(section, ["Outcome", "Check", "Value", "Limits", "Reason", "What to do"], [
                [OUTCOMES[check["outcome"]], spaced(check["metric"]), shown(check["value"]), limits(check), reason(check), check["action"] or ""] for check in checks], [check["outcome"] for check in checks])
            if verdict["information"]:
                add(section, "p", "These values were measured, but nothing judges them:")
                add_table(section, ["Measurement", "Value"], [[spaced(entry["metric"]), shown(entry["value"], entry["reason"])] for entry in verdict["information"]])
        if provisional := [spaced(check["metric"]) for verdict in self.verdicts for check in verdict["checks"] if check["provisional"]]:
            add(section, "p", f"These checks use provisional limits, which have not been validated: {', '.join(provisional)}.")
        add(section, "h3", "Number of chromosomes")
        add(section, "p", NUMBER_IN_REPORT)
        add(section, "h3", "What these checks cannot tell")
        add_list(section, dict.fromkeys(text for verdict in self.verdicts for text in verdict["limitations"]))

    def origin(self):
        section, request = self.page.section("How the results were made"), self.request
        release, acceptance = request["release"], request["acceptance"]
        add_fields(section, [
            ("Sample in the pipeline", self.record["sample"]), ("Number of chromosomes", "See the section on quality."), ("Pipeline release", release["pipeline"]),
            ("Science profile", f"version {release['science_profile']}"), ("Reference bundle", release["reference_bundle"]),
            ("Acceptance record", f"{acceptance['record']}, {acceptance['accepted_on']}" if acceptance else f"None. {request['not_accepted']}")])
        if acceptance:
            add(section, "h3", "Validated performance")
            add_table(section, ["Class of variants", "Known variants that were found", "Calls that were true", "What was measured"], [
                [entry["title"], performance(entry["sensitivity"]), performance(entry["precision"]),
                 f"Only {self.scope_as_text(entry['scope'])}" if entry["scope"] else "The record does not say it. Another method confirmed these variants in patients."] for entry in acceptance["classes"]])
            add(section, "p", "The percentages are one-sided 95% lower bounds. Each is only about what was measured. Nobody checks whether a variant of this sample is in such a region.")
            if scopes := [entry["scope"] for entry in acceptance["classes"] if entry["scope"]]:
                measured = {(scope["genome"], scope["campaign_sha256"]) for scope in scopes}
                add_table(section, ["Genome", "Depth", "Run ID", "Basecall model", "Modified-base model"], [
                    [campaign["genome"], f"{campaign['depth']:g}", *(run[name] for name in ("run_id", "basecall_model", "modified_base_model"))]
                    for campaign in acceptance["campaigns"] if (campaign["genome"], campaign["sha256"]) in measured for run in campaign["runs"]])
                add_list(section, dict.fromkeys(f"{scope['genome']}: {text}" for scope in scopes for text in scope["limitations"]))
        add(section, "h3", "Sequencing runs")
        add_table(section, ["Run", "Run ID", "Basecall model", "Modified-base model", "Sequencer software"], [
            [run["key"], run["run_id"], run["basecall_model"], run["modified_base_model"], run["sequencer_software"]] for run in self.stated["runs"]])
        add_databases(section, self.facts)
        add(section, "h3", "Tools")
        add_table(section, ["Tool", "Version", "Used by"], versions_as_rows(self.facts))
        if request["provisional"]:
            add(section, "h3", "Settings that have not been validated")
            add_table(section, ["Stage", "Setting", "Value"], [[spaced(stage), spaced(name), shown(value)] for stage, values in request["provisional"].items() for name, value in values.items()])

    def review(self):
        section = self.page.section("Review")
        add_table(section, ["Name", "Staff ID", "Date", "Comment"], [[signature["name"], signature["staff_id"], signature["signed_on"], signature["comment"]] for signature in self.record["signatures"]])
        add(section, "p", "The names are those in the review record. The pipeline checked that the record names two different people and was made for these results. It did not check who wrote the record.")


def scope_in_short(scope):
    """What a claim is about, behind its title. The section on how the results were made has all of it."""
    if not scope:
        return ""
    return f" ({f'{lengths_as_text(scope)}, ' if scope['shortest'] else ''}{chromosomes_as_text(scope['chromosomes'])} only)"


def shown(value, reason=None):
    if value is None:
        return f"Not measured. {reason}" if reason else "Not measured"
    if isinstance(value, list):
        return ", ".join(map(shown, value))
    if isinstance(value, dict):
        return "; ".join(f"{spaced(name)}: {shown(entry)}" for name, entry in value.items())
    return f"{value:,}" if type(value) in (int, float) else str(value)


def limits(check):
    threshold = check["threshold"]
    texts = [f"{spaced(name)} {shown(threshold[name])}" for name in ("stop_below", "flag_below", "flag_above", "stop_above") if name in threshold]
    if "expected" in threshold:
        texts.append(f"expected {' or '.join(threshold['expected'])}")
    return "; ".join(texts) + (" (not validated)" if check["provisional"] else "")


def reason(check):
    if check["reason"] or check["outcome"] == "pass":
        return check["reason"] or ""
    return "The value is not an expected one." if "expected" in check["threshold"] else "The value is outside the limits."


def performance(measure):
    """What the validation showed, also if it was not enough. The bound is rounded down, because 98.999% must not look like 99%."""
    if measure is None:
        return "No target was set"
    parts = []
    if not measure["shown"]:
        parts.append(f"Not validated. {measure['reason']}")
    if measure["total"]:
        bound = (Decimal(repr(measure["lower_bound"])) * 100).quantize(Decimal("0.01"), ROUND_FLOOR)
        target = float(100 * Decimal(repr(measure["target"])))
        parts.append(f"At least {bound}% (target {target:g}%), {measure['right']:,} of {measure['total']:,} in {plural(measure['samples'], 'person', 'people')}")
    return " ".join(parts)


if __name__ == "__main__":
    run(main)
