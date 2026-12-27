"""Write the report on one sample, for the clinician who asked the question. It says only what two people signed, and what the results say about that.

The Task carries this text in its command, behind that of the other modules. Everything that people wrote comes from files: review.json names the signed record. Others can read arguments and job logs,
so no message shows a name or a finding.
"""

from decimal import ROUND_FLOOR, Decimal

# The outcomes of a check in a sample that gets a report. A check that was not assessed must never look like a passed one.
OUTCOMES = {"flag": "Flag", "not_assessed": "Not assessed", "pass": "Passed"}
AGAIN = "Review the sample again."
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
    # The pipeline checks this before it plans a report. It is so important that nobody can go around it.
    if not record["page"]["secondary_findings"] and any(entry["decision"] == "report" and not entry["about_question"] for entry in (*record["variants"], *record["findings"])):
        raise Refused("The review record reports something that is not about the question of the referral, and the patient has not agreed to such findings.")
    items = [*reported_variants(record), *reported_findings(record)]
    candidates = {candidate["id"]: candidate for candidate in candidates_of({item.name for item in items})}
    for item in items:
        item.candidate = candidates.get(item.name)
    ReportPage(request, record, stated, json.loads(facts_text), verdicts, items).write()
    write_versions()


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


# What the results say about the signed entries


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
    with open("signed.bed", "w", encoding="utf-8") as output:
        output.writelines(f"{entry['chromosome']}\t{max(entry['position'] - 1, 0)}\t{max(entry['position'], 1)}\n" for entry in record["variants"])
    process = subprocess.run(["tabix", "--print-header", "--unique", "--regions", "signed.bed", INDEXED], capture_output=True, text=True, check=True)
    rules, found, at = {}, {}, {}
    for line in process.stdout.splitlines():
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


def reported_findings(record):
    if not record["findings"]:
        return
    document = read(FINDINGS)
    rules = {rule["name"]: rule["reason"] for rule in document["confirmation_rules"]}
    known = {finding["id"]: (module, locus, finding) for module in document["modules"] for locus in module["loci"] for finding in locus["findings"] or []}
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
        self.request, self.record, self.stated, self.facts, self.verdicts, self.items = request, record, stated, facts, verdicts, items
        self.classes = {entry.get("key"): entry for entry in (request["acceptance"] or {"classes": []})["classes"]}
        self.reported = {item.name: item for item in items}
        self.always = self.rules_for_all()
        signed_on = max(signature["signed_on"] for signature in record["signatures"])
        self.page = Page(f"Report on sample {stated['sample_id']}", [f"Genome sequencing with long reads. Signed on {signed_on}."], *mark_of(request))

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
        if flagged := [spaced(check["metric"]) for gate in facts["quality"] for check in gate["not_passed"]]:
            items.append(f"The quality of the sample has open points: {listed(flagged)}. See the section on quality.")
        items.append("The reviewers can have seen things that they do not report here. Ask the laboratory about findings that have nothing to do with the question.")
        add_list(section, items)
        add(section, "p", "The section on what was not looked at has the details and the reasons.", class_="note")

    def validation_as_text(self):
        if not self.request["acceptance"]:
            return f"The laboratory has not validated how well this release finds any kind of variant. {self.request['not_accepted']}"
        good = [entry["title"] for entry in self.classes.values() if entry["claimable"]]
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
            add(section, "p", "PASS means that more than one independent kind of evidence, or a caller with its own quality limit, shows the variant. “Not sure (check)” means that a reason speaks against it. "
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
        yield "Is it sure?", [confidence(variant), self.class_as_text(item.class_key, sure=variant["tier"] == "PASS")]
        yield "Confirm with another method", [*self.to_confirm(item, variant["confirm"], variant["why_check"])]
        yield "Inheritance", gene and gene["inheritance"] and f"Known diseases of {gene['gene_name']}: {listed(gene['inheritance'])}."
        if candidate:
            yield "ClinVar", [clinvar(found) for found in candidate["clinvar"]] or "ClinVar has no record of it, or was not used."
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

    def class_as_text(self, key, sure=True):
        """Whether the laboratory validated this kind of variant. Without an acceptance record, the start of the section says it once for all."""
        if not self.request["acceptance"]:
            return ""
        if not self.validated(key):
            return f"Not validated: the laboratory has not shown how well it finds this kind ({class_title(key).lower()})."
        if not sure:
            return f"Outside of the validation: this kind was validated ({self.classes[key]['title']}), but a call that is not sure does not count as validated."
        return f"The laboratory validated this kind: {self.classes[key]['title']}."

    def second_variant(self, item):
        if not item.candidate:
            return None
        lines = []
        for gene in item.candidate["genes"]:
            for pair in gene["partners"]:
                if other := self.reported.get(pair["id"]):
                    lines.append(self.pair(pair, item, other, gene))
            lines += [f"{self.title(self.reported[pair['id']])} changes the same three bases of the code. The annotation judged each of the two alone, and together they can have another effect."
                      for pair in gene["same_codon"] if pair["id"] in self.reported]
            if gene["one_hit"]:
                lines.append(" ".join([f"Diseases of {gene['gene_name']} need a change of both copies, and only this one was found. That is a reason to look further, and no result.", *self.gaps_of(gene)]))
        return lines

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
        yield "By", self.module_title(item.module["module"])
        yield "Is it sure?", self.class_as_text(item.class_key)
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
        items = [*not_judged_as_text(facts), *filter(None, [one_copy_as_text(facts)]), *not_run_as_text(facts)]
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
            return f"Yes. Found: {performance(entry['sensitivity'])}"
        reasons = [measure["reason"] for measure in (entry["sensitivity"], entry["precision"]) if measure and measure["reason"]]
        return " ".join(["No.", *reasons])

    # Quality, origin, and review

    def quality(self):
        section = self.page.section("Quality of the sample")
        for verdict in self.verdicts:
            add(section, "h3", f"Checks after the {spaced(verdict['gate'])}")
            open_checks = [check for check in verdict["checks"] if check["outcome"] != "pass"]
            add(section, "p", "The sample is flagged: the first checks in this table did not pass, or could not be made. Read the results with that in mind." if open_checks else "Every check passed.")
            checks = open_checks + [check for check in verdict["checks"] if check["outcome"] == "pass"]
            add_table(section, ["Outcome", "Check", "Value", "Limits", "Reason", "What to do"], [
                [OUTCOMES[check["outcome"]], spaced(check["metric"]), shown(check["value"]), limits(check), reason(check), check["action"] or ""] for check in checks], [check["outcome"] for check in checks])
            if verdict["information"]:
                add(section, "p", "These values were measured, but nothing judges them:")
                add_table(section, ["Measurement", "Value"], [[spaced(entry["metric"]), shown(entry["value"], entry["reason"])] for entry in verdict["information"]])
        if provisional := [spaced(check["metric"]) for verdict in self.verdicts for check in verdict["checks"] if check["provisional"]]:
            add(section, "p", f"These checks use provisional limits, which have not been validated: {', '.join(provisional)}.")
        add(section, "h3", "What these checks cannot tell")
        add_list(section, dict.fromkeys(text for verdict in self.verdicts for text in verdict["limitations"]))

    def origin(self):
        section, request = self.page.section("How the results were made"), self.request
        release, acceptance = request["release"], request["acceptance"]
        add_fields(section, [
            ("Sample in the pipeline", self.record["sample"]), ("Chromosomes by the reads", self.facts["karyotype"].replace("_", " ")), ("Pipeline release", release["pipeline"]),
            ("Science profile", f"version {release['science_profile']}"), ("Reference bundle", release["reference_bundle"]),
            ("Acceptance record", f"{acceptance['record']}, {acceptance['accepted_on']}" if acceptance else f"None. {request['not_accepted']}")])
        if acceptance:
            add(section, "h3", "Validated performance")
            add_table(section, ["Class of variants", "Known variants that were found", "Calls that were true"], [
                [entry["title"], performance(entry["sensitivity"]), performance(entry["precision"])] for entry in acceptance["classes"]])
            add(section, "p", "The percentages are one-sided 95% lower bounds.")
        add(section, "h3", "Sequencing runs")
        add_table(section, ["Run", "Run ID", "Basecall model", "Modified-base model", "Sequencer software"], [
            [run["key"], run["run_id"], run["basecall_model"], run["modified_base_model"], run["sequencer_software"]] for run in self.stated["runs"]])
        add(section, "h3", "Databases")
        add_table(section, ["Database", "Version", "Used", "For", "License"], databases_as_rows(self.facts))
        add(section, "h3", "Tools")
        add_table(section, ["Tool", "Version", "Used by"], versions_as_rows(self.facts))
        if request["provisional"]:
            add(section, "h3", "Settings that have not been validated")
            add_table(section, ["Stage", "Setting", "Value"], [[spaced(stage), spaced(name), shown(value)] for stage, values in request["provisional"].items() for name, value in values.items()])

    def review(self):
        section = self.page.section("Review")
        add_table(section, ["Name", "Staff ID", "Date", "Comment"], [[signature["name"], signature["staff_id"], signature["signed_on"], signature["comment"]] for signature in self.record["signatures"]])
        add(section, "p", "The names are those in the review record. The pipeline checked that the record names two different people and was made for these results. It did not check who wrote the record.")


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
