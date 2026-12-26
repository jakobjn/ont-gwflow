"""Write what two people need for the review of one sample: a page, a table of every candidate, the reads around the shown ones, and a record that lacks only what they add.

The Task carries this text in its command, behind that of the other modules. The results are in the directory results, by their names. No message shows a name or a finding, because others can
read the job log.
"""

# The groups of candidates on the page. A group with `limit` shows the first ones by rank, and the others always show all of theirs.
GROUPS = {
    "module": (None, "Found by a special analysis"),
    "clinvar": (None, "ClinVar has it as pathogenic, or the classifications there conflict"),
    "contradiction": (None, "The reads and the parents contradict each other about its copy"),
    "new": ("of_group", "It can be new: no parent has it"),
    "both_copies": ("of_group", "Both copies of a gene can be hit: every copy has it, or the other copy has another candidate"),
    "unknown_pair": ("of_group", "The gene has another candidate, and nobody knows whether both are on the same copy"),
    "one_hit": ("of_group", "One hit in a recessive gene, and no second one was found"),
    "panel": ("of_group", "In a gene of the panel"),
    "hpo": ("of_group", "In a gene with a link to an HPO term of the referral"),
    "structural": ("of_group", "A structural or copy-number variant"),
    "check": ("of_group", "Not sure: marked check"),
    "effect_unknown": ("of_group", "Nobody knows its effect"),
    "best": ("best", "The first ones by rank, whatever the reason"),
}
COMPACT = 20  # A module with more findings gets one table for all, and no card for each
COLUMNS = ("rank", "points", "on_the_page", "groups", "id", "kind", "gene", "change", "place_for_igv", "sure", "why_not_sure", "copies", "in_panel", "hpo_terms", "consequences", "hgvsc", "hgvsp", "clinvar",
           "highest_frequency", "pairs", "parents", "entry_for_the_record")


def main(request):
    facts = gather(request, json.loads(Path("referral.json").read_text(encoding="utf-8")))
    text = json.dumps(facts, indent=2, ensure_ascii=False) + "\n"
    Path("facts.json").write_text(text, encoding="utf-8")
    chosen = Chosen(request["limits"])
    shown = chosen.read()
    page_facts = {"candidates": chosen.total, "shown": len(shown), "parents": compared(facts), "facts": hashlib.sha256(text.encode()).hexdigest()}
    index = read_index("reference.fa.fai")
    places = Places({contig: length for contig, (length, *_) in index.items()}, request["limits"]["flank_bases"], request["limits"]["whole_bases"])
    loci = {name: places.add(title(candidate), candidate_places(candidate, facts)) for name, candidate in shown.items()}
    merged = places.merged()
    write_evidence(request, index, places, merged)
    write_table(chosen, places)
    write_record(request, facts, page_facts)
    ReviewPage(request, facts, chosen, shown, loci).write()
    write_versions()


def compared(facts):
    """The parents about whom the page says something."""
    family = facts["family"]
    if not family or family["state"] != "compared":
        return []
    return [parent["parent"] for parent in family["parents"] if parent["compared"]]


def candidate_places(candidate, facts):
    if candidate["variant"]:
        yield from parts_of(entry_of(candidate["id"], candidate["variant"]))
        return
    regions = candidate["finding"]["regions"]
    if not regions:
        regions = [region for module in facts["modules"] if module["module"] == candidate["finding"]["module"] for locus in module["loci"] if locus["name"] == candidate["finding"]["locus"]
                   for region in locus["regions"]]
    yield from ((region["chromosome"], region["start"], region["end"]) for region in regions)


# Which candidates the page shows


def rules_of(candidate):
    return {reason["rule"] for reason in candidate["reasons"]} | {reason["rule"] for gene in candidate["genes"] for reason in gene["reasons"]}


def pairs_of(candidate):
    for gene in candidate["genes"]:
        for pair in gene["partners"]:
            yield gene, pair
        for pair in gene["same_codon"]:
            yield gene, pair


def groups_of(candidate):
    """Every group in which a reviewer would look for this candidate."""
    rules, variant = rules_of(candidate), candidate["variant"]
    pairs = [pair for _, pair in pairs_of(candidate)]
    origin = (candidate.get("parents") or {}).get("origin")
    belongs = {
        "module": candidate["kind"] == "finding" or "module_finding" in rules, "clinvar": bool(rules & {"clinvar_pathogenic", "clinvar_conflicting"}),
        "contradiction": any(map(disagree, pairs)), "new": origin == "new" or "new" in rules,
        "both_copies": bool(rules & {"every_copy", "other_copy"}), "unknown_pair": any(pair["phase"] == "unknown" for pair in pairs),
        "one_hit": any(gene["one_hit"] for gene in candidate["genes"]), "panel": any(gene["in_panel"] for gene in candidate["genes"]), "hpo": any(gene["hpo_terms"] for gene in candidate["genes"]),
        "structural": bool(variant) and variant["class"] != "small", "check": bool(variant) and variant["tier"] != "PASS", "effect_unknown": "effect_unknown" in rules, "best": True,
    }
    return [name for name in GROUPS if belongs[name]]


class Chosen:
    """Which candidates the page shows, by the rule that it states. The file can be large, so it is read line by line, and only the shown candidates stay in memory."""

    def __init__(self, limits):
        self.limits = limits
        self.total, self.of_group, self.shown_of = 0, Counter(), Counter()

    def lines(self):
        with Path("results", CANDIDATES).open(encoding="utf-8") as lines:
            yield from map(json.loads, lines)

    def read(self):
        """The shown candidates by their ID, in the order of their rank."""
        self.names, beside = {}, set()
        for candidate in self.lines():
            self.total += 1
            groups = groups_of(candidate)
            wanted = False
            for name in groups:
                limit = self.limits.get(GROUPS[name][0])
                self.of_group[name] += 1
                if limit is None or self.of_group[name] <= limit:
                    wanted = True
            if wanted:
                self.names[candidate["id"]] = groups
                beside.update(pair["id"] for _, pair in pairs_of(candidate) if pair["phase"] != "same_copy" or disagree(pair))
        # A shown candidate names its partners, so they have to be there too.
        shown = {}
        for candidate in self.lines():
            if candidate["id"] in self.names or candidate["id"] in beside:
                shown[candidate["id"]] = candidate
                self.names.setdefault(candidate["id"], groups_of(candidate))
                self.shown_of.update(self.names[candidate["id"]])
        return shown


def write_table(chosen, places):
    """Every candidate, with its entry for the review record, also those that the page does not show."""
    with open("candidates.tsv", "w", encoding="utf-8", newline="") as output:
        output.write("\t".join(COLUMNS) + "\n")
        for candidate in chosen.lines():
            output.write("\t".join(map(cell, row_of(candidate, chosen, places))) + "\n")


def row_of(candidate, chosen, places):
    gene, variant = main_gene(candidate), candidate["variant"]
    effect = one_change(gene)
    entry = entry_for_record(candidate)
    parts = parts_of(entry) if variant else [(region["chromosome"], region["start"], region["end"]) for region in candidate["finding"]["regions"]]
    return (
        candidate["rank"], candidate["points"], candidate["id"] in chosen.names, ", ".join(groups_of(candidate)), candidate["id"], candidate["kind"], gene and gene["gene_name"],
        change(entry) if variant else candidate["finding"]["summary"], " ".join(f"{contig}:{start + 1}-{max(end, start + 1)}" for contig, start, end in parts),
        variant and variant["tier"], variant and ", ".join(variant["why_check"]), variant and variant["zygosity"], gene and gene["in_panel"], gene and ", ".join(gene["hpo_terms"] or []),
        effect and ", ".join(effect["consequences"]), effect and effect["hgvsc"] and f"{effect['transcript_id']}:{effect['hgvsc']}", effect and effect["hgvsp"],
        "; ".join(found["classification"] for found in candidate["clinvar"]), " ".join(filter(None, highest_frequency(candidate)[::-1])) if variant else None,
        "; ".join(f"{pair['id']} ({pair['phase']})" for _, pair in pairs_of(candidate)), (candidate.get("parents") or {}).get("origin"), json.dumps(entry, ensure_ascii=False))


def entry_for_record(candidate):
    """What a reviewer copies into the review record. The decision is empty, so nobody can sign it by mistake."""
    start = entry_of(candidate["id"], candidate["variant"]) if candidate["variant"] else {"id": candidate["id"], "summary": candidate["finding"]["summary"]}
    return start | {"decision": "", "comment": "", "name_parents": None}


# The files beside the page


def write_evidence(request, index, places, merged):
    # samtools and a session need a place, and a sample can have no candidate.
    merged = merged or [[next(iter(index)), 0, 1]]
    with open("places.bed", "w", encoding="utf-8") as output:
        output.writelines(f"{contig}\t{start}\t{end}\n" for contig, start, end in merged)
    tracks = []
    for name, title_of in ("reads", "Reads of the sample"), ("mother", "Reads of the mother"), ("father", "Reads of the father"):
        if name in request["alignments"]:
            cut_reads(f"{name}_all.bam", f"{name}_all.bam.bai", f"{name}.bam", "places.bed")
            tracks.append((f"{name}.bam", "bam", title_of))
    cut_table(Path("results", ANNOTATED), "calls.vcf.gz", "places.bed")
    write_genes(merged)
    write_reference(index, merged)
    mark, _ = mark_of(request)
    write_session([("calls.vcf.gz", "vcf", "Variants"), ("genes.gff3", "gff3", "Genes"), *tracks], places.named, merged, mark)


def write_record(request, facts, page):
    """The review record without what the reviewers add. `page`, `results`, and `quality` are compared again before a report is written."""
    signature = dict.fromkeys(["name", "staff_id", "signed_on", "comment"], "")
    record = {"schema_version": 2, "sample": request["sample"], "runs": request["runs"], "release": request["release"], "results": json.loads(Path("checksums.json").read_text()),
              "quality": facts["quality"], "page": page, "sample_id": "", "conclusion": [], "variants": [], "findings": [], "signatures": [signature, signature]}
    Path("unsigned.json").write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def write_versions():
    text = subprocess.run(["samtools", "--version"], capture_output=True, text=True, check=True).stdout.splitlines()
    versions = {"python": sys.version.split()[0], "samtools": text[0].split()[-1], "htslib": text[1].split()[-1]}
    Path("versions.json").write_text(json.dumps(versions, indent=2) + "\n")


# The page


class ReviewPage:
    def __init__(self, request, facts, chosen, shown, loci):
        self.request, self.facts, self.chosen, self.shown, self.loci = request, facts, chosen, shown, loci
        self.parents = {parent["parent"]: parent for parent in (facts["family"] or {}).get("parents", [])}
        self.anchors = {name: f"candidate-{number}" for number, name in enumerate(shown, start=1)}
        self.page = Page(f"Review of sample {request['sample']}", ["For the two people who review this sample. This is not the report, and nobody else should get it."], *mark_of(request))

    def write(self):
        self.contents = add(self.page.content, "ul", class_="contents")
        self.before()
        self.question()
        self.candidates()
        self.modules()
        self.new_variants()
        self.not_looked_at()
        self.reads()
        self.signing()
        self.origin()
        Path("review.html").write_text(self.page.html(), encoding="utf-8")

    def section(self, name, text):
        add(add(self.contents, "li"), "a", text, href=f"#{name}")
        return self.page.section(text, name)

    def before(self):
        section, facts = self.section("before", "Before you decide"), self.facts
        contradictions = self.chosen.of_group["contradiction"]
        warnings = [f"{plural(contradictions, 'candidate')} {'has' if contradictions == 1 else 'have'} a pair where the reads and the parents contradict each other. Look at the reads of each."] if contradictions else []
        warnings += [f"Quality: {action_of(check)}" for gate in facts["quality"] for check in gate["not_passed"]]
        if warnings:
            add(section, "h3", "Look at this first")
            add_list(section, warnings)
        referral = facts["referral"]
        add_fields(section, [
            ("Sample ID", "Copy it from the referral into the record. It is not on this page, so that a mix-up of two samples can be noticed."),
            ("Sample", referral.get("specimen_type")),
            ("Chromosomes", f"{facts['karyotype'].replace('_', ' ')}, as the depth of the reads shows them. Compare them with the referral."),
            ("Quality checks", "Every check passed." if not any(gate["not_passed"] for gate in facts["quality"]) else "See above."),
            ("Gene panel", panel_as_text(facts)),
            ("Consent of the patient", [f"{sentence(spaced(name))[:-1]}: {shown_consent(value)}" for name, value in (referral.get("consent") or {}).items()] or "The run manifest states none."),
            ("Findings that are not about the question", "The laboratory has not decided yet what to do with them. Look at the consent above, and decide with whoever is responsible before you report one."),
            ("Parents", self.about_parents()),
            ("Did not run", [f"{name}: {why}" for name, why in not_run(facts)] or "Everything that can run did run."),
        ])

    def about_parents(self):
        family = self.facts["family"]
        if family is None:
            return "The run manifest names no parents for this sample."
        if family["state"] == "withheld":
            return family["text"]
        lines = [family["text"]]
        for parent in family["parents"]:
            role = sentence(PARENTS[parent["parent"]])[:-1]
            consent = (parent.get("consent") or {}).get("secondary_findings")
            lines.append((f"{role} was compared." if parent["compared"] else f"{role} was not compared. {parent['reason']['text']}")
                         + f" Consent to findings about {'her' if parent['parent'] == 'mother' else 'him'} that nobody asked for: {shown_consent(consent)}.")
        if self.parents:
            lines.append("Every answer about a parent is also a result of that parent, so think of the consent before you let the report name one.")
        return lines + family["limitations"]

    def question(self):
        section, ranking = self.section("question", "The question of the referral"), self.facts["ranking"]
        add(section, "h3", "Symptoms, as terms of HPO")
        if ranking["hpo_terms"]:
            add_table(section, ["Given", "Name", "Linked genes", "Note"], [
                [term["given"], term["name"] or "Not known", f"{term['genes']:,}",
                 " ".join(filter(None, [term["problem"], term["genes_not_found"] and f"The annotation does not have {listed(term['genes_not_found'])}, so nobody looked there."]))]
                for term in ranking["hpo_terms"]])
        else:
            add(section, "p", "The referral has none, so the order of the candidates knows nothing about the patient.")
        add(section, "h3", "Genes of the panel")
        add(section, "p", panel_as_text(self.facts))
        panel_table(section, self.facts, candidates=True)

    def candidates(self):
        section, chosen, limits = self.section("candidates", "Candidates"), self.chosen, self.request["limits"]
        ranking = self.facts["ranking"]
        if not chosen.total:
            add(section, "p", "The ranking found no candidate. Read the next sections before you write that nothing was found.", class_="strong")
        else:
            hidden_ones = chosen.total - len(self.shown)
            add(section, "p", f"This page shows {len(self.shown):,} of {plural(chosen.total, 'candidate')}." + (f" {hidden_ones:,} are only in the file candidates.tsv, which has every one of them." if hidden_ones else ""),
                class_="strong")
            add(section, "p", "The rank is an order for reading and no judgment. Its points have not been validated, so do not leave a candidate out because of its rank. "
                              f"The page shows everything of the groups marked “all”. Of each other group it shows the first {limits['of_group']:,} by rank, and of all candidates the first {limits['best']:,}. "
                              "A candidate that is shown brings the other ones of its pair with it. One candidate can be in several groups.")
            add_table(section, ["Group", "Candidates", "On this page", "How to find the others"], [
                [f"{name}: {GROUPS[name][1]}", f"{chosen.of_group[name]:,}", "all" if chosen.shown_of[name] == chosen.of_group[name] else f"{chosen.shown_of[name]:,}",
                 "" if chosen.shown_of[name] == chosen.of_group[name] else f"candidates.tsv: on_the_page is no, and groups has {name}"]
                for name in GROUPS if chosen.of_group[name]])
        left = ranking["not_ranked"]
        add(section, "p", f"The sample has {plural(ranking['records'], 'variant')} in all. Of these, {left['no_effect']:,} have no effect that the annotation knows, {left['no_gene']:,} touch no gene, and "
                          f"{left['effect_unknown']:,} have an effect that nobody knows. They are no candidates, and are only in the result annotation/variants.")
        add_list(section, self.facts["limitations"]["ranking"])
        ones = [candidate for candidate in self.shown.values() if candidate["kind"] == "variant"]
        if self.shown:
            add(section, "h3", "Overview")
            many = {module for module, number in Counter(one["finding"]["module"] for one in self.shown.values() if one["finding"]).items() if number > COMPACT}
            listed_here = [candidate for candidate in self.shown.values() if not candidate["finding"] or candidate["finding"]["module"] not in many]
            table = add_table(section, ["Rank", "Candidate", "Place", "Copies", "Sure", "Groups"], [self.overview(candidate) for candidate in listed_here])
            for line, candidate in zip(table.find("tbody"), listed_here):
                add(line[1], "a", title(candidate), href=f"#{self.anchors[candidate['id']]}")
            for module in self.facts["modules"]:
                if module["module"] in many:
                    add(section, "p", (("strong", f"Not in this table: {module['title']}."), " It has so many findings that they are in one table of their own, in the section on special analyses."))
        if ones:
            add(section, "h3", "Each candidate")
            for candidate in ones:
                self.card(section, candidate)

    def overview(self, candidate):
        """A row without the title, which gets a link."""
        groups = ", ".join(spaced(name) for name in self.chosen.names[candidate["id"]] if name != "best")
        if variant := candidate["variant"]:
            return candidate["rank"], "", place(entry_of(candidate["id"], variant)), variant["zygosity"].replace("_", " "), variant["tier"].replace(";", ", "), groups
        return candidate["rank"], "", " ".join(self.loci[candidate["id"]][:2]), "", "", groups

    def card(self, section, candidate):
        card = add(section, "div", class_="item", id=self.anchors[candidate["id"]])
        variant, gene = candidate["variant"], main_gene(candidate)
        entry, effect = entry_of(candidate["id"], variant), one_change(gene)
        add(card, "h3", f"{candidate['rank']:,}. {title(candidate)}")
        add_fields(card, [
            ("Variant", f"{place(entry)}. {change(entry)}" + (f". {names_of(effect)}" if effect else "")),
            ("Effect", [effect_as_text(one) + (f" In {one['transcript_id']}, {CHOICES[one['choice']]}." if one["choice"] != "mane_select" else "") for one in gene["transcripts"]] if effect else self.no_effect(candidate)),
            ("Copies", sentence(copies(variant))),
            ("Sure", confidence(variant)),
            ("Inheritance", gene and gene["inheritance"] and f"Diseases of {gene['gene_name']}: {listed(gene['inheritance'])}."),
            ("ClinVar", [clinvar(found) for found in candidate["clinvar"]] or "No record, or ClinVar was not used."),
            ("Frequency", [f"{database_name(one['database'])} ({one['reads']} reads): {frequency(one)}" for one in candidate["frequencies"]]),
            ("Parents", self.parents_of(candidate)),
            ("Second hit", self.second_hit(candidate)),
            ("Same event", variant["same_event"] and f"These records are the same event, so report it once: {', '.join(variant['same_event'])}."),
            ("Special analyses", [self.of_module(name) for name in variant["findings"]]),
            ("Why it is here", [f"{reason['text'].rstrip('.')} ({reason['points']:+d}, {spaced(reason['source'])})." for reason in candidate["reasons"]]),
            ("Reads", self.where_to_look(candidate)),
        ])
        self.record_entry(card, candidate)

    def no_effect(self, candidate):
        said = [f"{tool['tool']}: {tool['reason']}" for tool in candidate["tools"] if tool["tool"] == "vep" and tool["reason"]]
        return said or "VEP says nothing about it."

    def of_module(self, name):
        finding = self.shown.get(name)
        return f"{finding['finding']['title']}: {finding['finding']['summary']}" if finding and finding["finding"] else f"See the finding {name}."

    def parents_of(self, candidate):
        parents = candidate.get("parents")
        if not parents:
            return None
        text = sentence(ORIGINS.get(parents["origin"], spaced(parents["origin"])))
        copy = f"The copy with it is from {PARENTS[parents['copy']] if parents['copy'] in PARENTS else 'both parents'}, by {COPY_BY.get(parents['copy_by'], spaced(parents['copy_by']))}." if parents["copy"] else None
        return [*filter(None, [text, *parent_answers(parents), copy])]

    def second_hit(self, candidate):
        lines = []
        for gene in candidate["genes"]:
            weakest = (gene["looked_at"] or {}).get("phase_weakest_link")
            lines += [pair_as_text(pair, self.name_of(pair["id"]), gene["gene_name"], weakest) for pair in gene["partners"]]
            lines += [f"Look at both together: {self.name_of(pair['id'])} changes the same codon of {gene['gene_name']}. {pair['text']}" for pair in gene["same_codon"]]
            if gene["partners_left_out"]:
                lines.append(f"Not compared with {listed(gene['partners_left_out'])}, because one of the two is frequent.")
            if gene["one_hit"]:
                lines.append(f"One hit is no result. Look further: {gene['one_hit']}")
        return lines

    def name_of(self, name):
        other = self.shown.get(name)
        return f"{title(other)} (rank {other['rank']:,})" if other else name

    def where_to_look(self, candidate):
        loci = self.loci[candidate["id"]]
        if not loci:
            return "No reads were cut out, because the reference does not have the place. Open the result haplotag/bam of the sample in IGV."
        return f"{' '.join(loci)} (copy this into the search box of IGV{', which then shows the places side by side' if len(loci) > 1 else ''})"

    def record_entry(self, card, candidate):
        details = add(card, "details")
        add(details, "summary", f"Entry for {'variants' if candidate['variant'] else 'findings'} in the review record")
        add(details, "pre", json.dumps(entry_for_record(candidate), indent=2, ensure_ascii=False))

    def modules(self):
        section = self.section("special", "Special analyses")
        add(section, "p", "Each of them looks at one place or asks one question, where the callers of the whole genome are not enough.")
        found = {}
        for candidate in self.shown.values():
            if candidate["finding"]:
                found.setdefault(candidate["finding"]["module"], []).append(candidate)
        for module in self.facts["modules"]:
            ones = found.get(module["module"], [])
            quiet = [locus["title"] for locus in module["loci"] if locus["state"] == "no_finding"]
            lost = [locus for locus in module["loci"] if locus["state"] == "not_assessed"]
            if len(lost) == len(module["loci"]):
                continue  # The section on what nobody looked at has it.
            add(section, "h3", module["title"])
            if len(ones) > COMPACT:
                add(section, "p", f"{plural(len(ones), 'finding')}. candidates.tsv has the entry of each for the review record, by its ID.")
                add_table(section, ["Rank", "Finding", "ID", "Reads"], [[one["rank"], one["finding"]["summary"], one["id"], " ".join(self.loci[one["id"]])] for one in ones])
            else:
                for one in ones:
                    card = add(section, "div", class_="item", id=self.anchors[one["id"]])
                    add(card, "h3", one["finding"]["title"])
                    add_fields(card, [("Found", one["finding"]["summary"]), ("Confirm", self.rules(one["finding"]["confirm"])),
                                      ("Why it is here", [f"{reason['text'].rstrip('.')} ({reason['points']:+d}, {spaced(reason['source'])})." for reason in one["reasons"]]),
                                      ("Reads", self.where_to_look(one))])
                    self.record_entry(card, one)
            if quiet:
                add(section, "p", f"Looked at, and nothing found: {'; '.join(quiet)}.")
            if lost:
                add(section, "p", "Not judged:")
                add_list(section, [f"{locus['title']}: {locus['not_assessed']['reason']}" for locus in lost])
            add_list(section, module["limitations"])

    def rules(self, names):
        reasons = {rule["name"]: rule["reason"] for rule in self.facts["confirmation_rules"]}
        return [reasons.get(name, spaced(name)) for name in names]

    def new_variants(self):
        family = self.facts["family"]
        if not family or family["state"] != "compared":
            return
        section = self.section("new", "Variants that can be new")
        add(section, "p", f"{family['new_variants']['text']} A variant that does nothing known to a gene is no candidate, so it is only here and in the result family/new_variants.")
        add_table(section, ["Kind", "What the parents say", "Sure", "In a repeat", "Variants"], [
            [spaced(group["kind"]), ORIGINS.get(group["origin"], spaced(group["origin"])), group["tier"], "yes" if group["repeat"] else "no", f"{group['records']:,}"] for group in family["new_variants"]["groups"]])
        if family["new_variants"]["expected"]:
            add(section, "p", "For comparison, how many new variants a child usually has:")
            add_list(section, [f"{listed(map(spaced, one['kinds']))}: {one['text']} ({one['source']})" for one in family["new_variants"]["expected"]])
        if NEW_VARIANTS in self.request["results"]:
            self.first_new_ones(section)
        if JOINT_CALLS in self.request["results"]:
            self.joint_calls(section)

    def first_new_ones(self, section):
        limit = self.request["limits"]["new_variants"]
        rows, total = [], 0
        with Path("results", NEW_VARIANTS).open(encoding="utf-8", newline="") as lines:
            for row in csv.DictReader(lines, delimiter="\t"):
                total += 1
                if len(rows) < limit:
                    rows.append(row)
        add(section, "h3", f"The first {len(rows):,} of {total:,}" if total > len(rows) else f"All {total:,}")
        add(section, "p", "The numbers of reads are those with the variant, those like the reference, and the others. Many others mean that the place is hard to read.")
        add_table(section, ["Variant", "Sure", "What the parents say", "Reads of the sample", "of the mother", "of the father"], [
            [f"{row['contig']}:{int(row['position']):,} {short(row['reference'])} > {short(row['alternative'])}", f"{row['tier']}{': ' + row['why_check'].replace('_', ' ') if row['why_check'] not in ('', '.') else ''}",
             {"new": "No parent has it", "maybe_parent": "A read of a parent shows it"}.get(row["origin"], spaced(row["origin"])), *(" / ".join(row[f"{person}_reads_{what}"] for what in ("with", "reference", "other")) for person in ("child", "mother", "father"))]
            for row in rows])

    def joint_calls(self, section):
        with Path("results", JOINT_CALLS).open(encoding="utf-8", newline="") as lines:
            alone = [row for row in csv.DictReader(lines, delimiter="\t") if row["records"] in ("", ".")]
        if alone:
            add(section, "h3", "Structural variants that only the joint call of the family shows")
            add(section, "p", "They have no record among the variants of the sample, so they are not sure, and the review record cannot take them. A person has to look at the reads.")
            add_table(section, ["Place", "Type", "Reads of the sample", "of the mother", "of the father"], [
                [f"{row['contig']}:{row['position']}-{row['end']}", TYPES.get(row["type"], row["type"]), *(f"{row[f'{person}_reads_with']} with, {row[f'{person}_reads_without']} without" for person in ("child", "mother", "father"))]
                for row in alone[:50]])
            if len(alone) > 50:
                add(section, "p", f"{len(alone) - 50:,} more are in the result family/joint_calls.")

    def not_looked_at(self):
        section, facts = self.section("limits", "What nobody looked at, and what can be missed"), self.facts
        items = [*not_judged_as_text(facts), *filter(None, [one_copy_as_text(facts)])]
        items += [f"{name} did not run. {why}" for name, why in not_run(facts)]
        items += [f"{entry['text']}" for entry in facts["ranking"]["not_used"] if entry["what"] != "tool"]
        items += [f"{name}: {why}" + (f" Genes: {', '.join(genes)}." if genes else "") for name, genes, why in never_judged(facts)]
        add_list(section, dict.fromkeys(items))
        rows = [[QUESTIONS.get(question, spaced(question)), percent(entry["share"]), "; ".join(f"{REASONS.get(one['reason'], spaced(one['reason']))} ({percent(one['share'])})"
                                                                                                  for one in sorted(entry["reasons"], key=lambda one: -one["share"]))]
                for question, entry in facts["unanswered"].items() if question in QUESTIONS]
        add(section, "h3", "How much of the genome has no answer")
        add_table(section, ["Question", "Share", "Why"], rows)
        add(section, "h3", "What the methods can never tell")
        add_list(section, [*facts["limitations"]["callset"], *dict.fromkeys(text for gate in facts["quality"] for text in gate["limitations"])])

    def reads(self):
        section = self.section("reads", "How to look at the reads")
        add_list(section, [
            "Copy the whole directory of this page to a place where only you can read it. The session works there too, and needs no network.",
            "Open IGV, choose Open Session in the menu File, and take session.xml.",
            "Copy the places of a candidate from this page or from candidates.tsv into the search box of IGV. Two places, such as the ends of a deletion, are then side by side.",
            "Color and group the reads by the tag HP to see the two copies. Reads without the tag could not be given to a copy.",
        ], "ol")
        add(section, "p", "The files have only the reads at the shown places. Elsewhere there are none, and the reference shows N, so an empty place there says nothing. "
                          "The depth of a large deletion or duplication does not show here, because only its ends are cut out.")
        add(section, "p", "For every other place, such as that of a candidate that this page does not show, open the results haplotag/bam and annotation/variants of the sample in IGV, "
                          "on a computer that can read the results.")

    def signing(self):
        section = self.section("record", "How to write and sign the review record")
        add_list(section, [
            "Copy unsigned.json from this directory to the directory of the reviews, with the name of the sample.",
            "Write sample_id, as in the referral.",
            "Write conclusion: the answer to the question of the referral, in words for the clinician. It is the first thing in the report. Say also if nothing explains the symptoms, and what that means here.",
            "For each candidate that you decide on, copy its entry into variants or findings. Write report or leave_out as its decision. What you report needs a comment, which the clinician reads. "
            "The report shows nothing that you leave out, and not its comment.",
            *(["For everything that you report, write true or false for name_parents. True lets the report say what the parents have, and that is also a result about them. Look at their consent first."]
              if compared(self.facts) else []),
            "Two different people sign: name, staff_id, signed_on as in 2026-12-31, and a comment, which can be empty. The report shows it.",
        ], "ol")
        add(section, "p", "For a variant that is no candidate, write the entry by hand from its record in annotation/variants. The report job compares each entry with the results, and refuses one that differs.")
        add(section, "p", "Do not change the other parts of the file. If a result changes later, the signatures no longer count, and the sample needs a new review.")

    def origin(self):
        section = self.section("origin", "Versions and databases")
        release = self.request["release"]
        add_fields(section, [("Pipeline", release["pipeline"]), ("Science profile", release["science_profile"]), ("Reference bundle", release["reference_bundle"])])
        add(section, "h3", "Databases")
        add_table(section, ["Database", "Version", "Used", "For", "License"], databases_as_rows(self.facts))
        add(section, "h3", "Tools")
        add_table(section, ["Tool", "Version", "Used by"], versions_as_rows(self.facts))


def shown_consent(value):
    if value is None:
        return "not stated"
    return "yes" if value else "no"


def short(bases_of):
    return bases_of if len(bases_of) <= 20 else f"{bases_of[:10]}… ({len(bases_of):,} bases)"


if __name__ == "__main__":
    run(main)
