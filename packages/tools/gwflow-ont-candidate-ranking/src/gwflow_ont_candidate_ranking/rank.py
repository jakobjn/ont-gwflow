"""Rank the variants and findings of one sample. Every place has its reasons, and every record that is no candidate says why."""

import csv
from collections import defaultdict
from dataclasses import dataclass, field

LONG = 100  # Longer alleles are only in the callset.
CLASSES = "small", "structural", "copy_number"
LIMITATIONS = [
    "The points and the limits are provisional. The laboratory has not validated them, so the rank is an order for reading and no classification.",
    "No tool here judges a change of the splicing deep in an intron, or a change of an enhancer or of another regulatory element. Such variants are only in annotated.vcf.gz.",
    "The ranking does not know the parents or other relatives, so a new variant looks like an inherited one.",
    "Two candidates in one gene are only on different copies for sure if the phase between them is right. The weakest link of the phase in the gene is beside them.",
    "The points do not depend on the share of the molecules of chrM or of the cells with the variant.",
]


def main(options):
    knowledge = Knowledge(options)
    ranking = Ranking(options, knowledge)
    with compressed("unranked.vcf.gz") as output:
        ranking.read_callset(output)
    ranking.read_findings()
    ranking.link_partners()
    ranked = ranking.ranked()
    write_candidates(ranked, ranking)
    write_variants(ranked)
    write_ranking(options, ranking, knowledge)
    versions = {"python": sys.version.split()[0], "htslib": subprocess.run(["bgzip", "--version"], capture_output=True, text=True, check=True).stdout.split()[2]}
    Path("versions.json").write_text(json.dumps(versions, indent=2) + "\n")


class Knowledge:
    """What is known about genes: whether somebody looked at each, the panel, and the links to HPO terms."""

    def __init__(self, options):
        with open("genes.tsv", newline="") as rows:
            self.genes = {row["gene_id"]: row for row in csv.DictReader(rows, delimiter="\t")}
        self.by_name, self.places = defaultdict(list), defaultdict(list)
        for name, row in self.genes.items():
            self.by_name[row["gene_name"]].append(name)
            self.by_name[name.partition(".")[0]].append(name)
            self.places[row["contig"]].append((int(row["start"]), int(row["end"]), name))
        for places in self.places.values():
            places.sort()
        referral = json.loads(Path("referral.json").read_text())
        self.files = options["files"]
        self.panel, self.panel_genes = self._read_panel(referral["gene_panel"])
        self.terms, self.linked, self.inheritance = self._read_terms(referral["hpo_terms"])

    def named(self, name):
        """The genes with a name, or with an ID without its version. A name that the annotation does not have stays as it is, so that nothing gets lost."""
        return self.by_name.get(name) or [name]

    def name_of(self, gene):
        return self.genes[gene]["gene_name"] if gene in self.genes else gene

    def touched_by(self, record):
        """The genes with a base that a structural variant removes, copies, or turns around, or with one of its ends."""
        if record.type in ("INS", "BND"):
            places = [(record.contig, record.position - 1, record.position)]
            if mate := re.search(r"[][](.+):([0-9]+)[][]", record.alt):
                places.append((mate[1], int(mate[2]) - 1, int(mate[2])))
        else:
            places = [(record.contig, record.position, max(record.end, record.position + 1))]
        return [name for contig, start, end in places for first, last, name in self.places.get(contig, ()) if first < end and start < last]

    def looked_at(self, gene):
        row = self.genes.get(gene)
        return row and {name: row[name] for name in (*CLASSES, "phase")} | {"phase_weakest_link": None if row["phase_weakest_link"] == "." else row["phase_weakest_link"]}

    def _read_panel(self, name):
        if name is None:
            return None, None
        panel = {"name": name, "used": False, "problem": None, "genes": [], "genes_not_found": []}
        if "gene_panels" not in self.files:
            panel["problem"] = "The reference bundle has no gene_panels, so nobody knows which genes the panel has."
            return panel, None
        with open("gene_panels.tsv", newline="") as rows:
            wanted = {row["gene"] for row in csv.DictReader(rows, delimiter="\t") if row["panel"] == name}
        if not wanted:
            panel["problem"] = "The gene_panels of the reference bundle has no panel with this name."
            return panel, None
        found = {gene for item in wanted for gene in self.by_name.get(item, ())}
        panel |= {"used": True, "genes_not_found": sorted(item for item in wanted if item not in self.by_name)}
        return panel, found

    def _read_terms(self, given):
        """What became of each term, the terms of each gene, and how the diseases of each gene are inherited."""
        terms = [{"given": term, "used": None, "name": None, "genes": 0, "problem": None} for term in given]
        if "hpo_genes" not in self.files:
            for term in terms:
                term["problem"] = "The reference bundle has no hpo_genes, so nobody knows which genes the term is linked to."
            return terms, None, None
        current = read_obo("hp.obo") if "hpo_terms" in self.files else None
        for term in terms:
            if current is None:
                term["used"] = term["given"]
            elif (used := current.get(term["given"])) is None:
                term["problem"] = "The version of HPO in the reference bundle does not have the term, or it is obsolete without a successor."
            else:
                term["used"], term["name"] = used
        wanted = defaultdict(list)
        for term in terms:
            wanted[term["used"]].append(term)
        linked, inheritance, genes = defaultdict(set), defaultdict(set), defaultdict(set)
        with open("phenotype_to_genes.txt", encoding="utf-8") as lines:
            columns = next(lines).rstrip("\n").split("\t")
            if columns[:4] != ["hpo_id", "hpo_name", "ncbi_gene_id", "gene_symbol"]:
                raise Refused("phenotype_to_genes.txt has other columns than expected")
            for line in lines:
                term, name, _, symbol, _ = line.split("\t", 4)
                if name.endswith(" inheritance") and name not in ("Mode of inheritance", "Mendelian inheritance", "Non-Mendelian inheritance"):
                    inheritance[symbol].add(name.removesuffix(" inheritance"))
                if term in wanted:
                    genes[term].add(symbol)
                    linked[symbol].add(term)
                    for entry in wanted[term]:
                        entry["name"] = entry["name"] or name
        for term in terms:
            term["genes"] = len(genes[term["used"]])
            if not term["problem"] and not term["genes"]:
                term["problem"] = "No gene has a known link to the term."
                term["used"] = None
        return terms, linked, inheritance


def read_obo(path):
    """The current ID and the name of each term, also by the IDs that it had before. An obsolete term without a successor is left out."""
    names, successors = {}, {}
    entry = {}
    for line in [*open(path, encoding="utf-8"), "[Term]\n"]:
        if line.startswith("["):
            if "id" in entry and "is_obsolete" not in entry:
                names[entry["id"][0]] = entry["name"][0]
                successors |= {old: entry["id"][0] for old in entry.get("alt_id", ())}
            elif "id" in entry and "replaced_by" in entry:
                successors[entry["id"][0]] = entry["replaced_by"][0]
            entry = {} if line.startswith("[Term]") else {"id": ["not a term"], "is_obsolete": ["true"]}
        elif ": " in line:
            key, _, value = line.rstrip("\n").partition(": ")
            entry.setdefault(key, []).append(value)
    found = {name: (name, title) for name, title in names.items()}
    for old in successors:
        new = successors[old]
        for _ in successors:  # A successor can have one too.
            if new in names:
                found[old] = new, names[new]
                break
            new = successors.get(new)
    return found


@dataclass
class Gene:
    """What a candidate does to one gene."""

    id: str
    transcripts: list = field(default_factory=list)
    reasons: list = field(default_factory=list)
    partners: list = field(default_factory=list)
    hit: bool = False  # Whether the candidate can disturb this gene, so that a second one matters

    @property
    def points(self):
        return sum(reason["points"] for reason in self.reasons)


@dataclass
class Candidate:
    id: str
    place: tuple
    record: Record | None = None
    finding: dict | None = None
    reasons: list = field(default_factory=list)
    genes: dict = field(default_factory=dict)
    frequencies: list = field(default_factory=list)
    clinvar: list = field(default_factory=list)
    tools: list = field(default_factory=list)
    frequent: bool = False

    @property
    def best(self):
        return max(self.genes.values(), key=lambda gene: gene.points, default=None)

    @property
    def points(self):
        return sum(reason["points"] for reason in self.reasons) + (self.best.points if self.genes else 0)


class Tool:
    """The result of one tool, or the reason why there is none."""

    def __init__(self, name, why_not):
        self.name, self.why_not, self.summary = name, why_not, None
        self.whole_classes, self.single = {}, {}
        if why_not is None:
            self.summary = json.loads(Path(f"annotations/{name}.json").read_text())
            for entry in self.summary["left_out"]:
                said = entry["state"], entry["reason"]
                if entry["class"]:
                    self.whole_classes[entry["class"]] = said
                self.single |= dict.fromkeys(entry["ids"] or (), said)

    def lines(self):
        """What it says about one record after the other. They are in the order of the callset, so one pass is enough."""
        if self.why_not is not None:
            return
        with decompressed(f"annotations/{self.name}.jsonl.gz") as lines:
            for line in lines:
                yield json.loads(line)

    def state(self, record, says):
        if self.why_not is not None:
            return "not_run", self.why_not
        if says:
            return "annotated", None
        return self.single.get(record.id) or self.whole_classes.get(record.kind) or ("nothing", None)


class Ranking:
    def __init__(self, options, knowledge):
        self.options, self.knowledge, self.points = options, knowledge, options["points"]
        self.candidates, self.records = {}, 0
        self.not_ranked = dict.fromkeys(("no_effect", "no_gene", "effect_unknown"), 0)
        self.order = {}
        self.tools = [Tool(name, why_not) for name, why_not in options["tools"].items()]
        self.findings = json.loads(Path("findings.json").read_text())
        self.by_finding = {finding["id"]: (module, locus, finding) for module in self.findings["modules"] for locus in module["loci"] for finding in locus["findings"] or ()}

    def reason(self, rule, text, source, gene=None, points=None):
        return {"rule": rule, "points": self.points[rule] if points is None else points, "source": source, "gene": gene, "text": text}

    # The records of the callset

    def read_callset(self, output):
        streams = [(tool, stream, next(stream, None)) for tool in self.tools for stream in [tool.lines()]]
        with decompressed("integrated.vcf.gz") as lines:
            for line in lines:
                if line.startswith("##contig"):
                    self.order[re.search("ID=([^,>]+)", line)[1]] = len(self.order)
                if line.startswith("#CHROM"):
                    output.writelines(f'##INFO=<ID={name},Number={number},Type={kind},Description="{text}">\n' for name, (number, kind, text) in self.options["info"].items())
                if line.startswith("#"):
                    output.write(line)
                    continue
                record, said = Record(line), {}
                self.records += 1
                for index, (tool, stream, following) in enumerate(streams):
                    if following and following["id"] == record.id:
                        said[tool.name] = following
                        streams[index] = tool, stream, next(stream, None)
                output.write(self.judge(record, said))
        if behind := [tool.name for tool, _, following in streams if following]:
            raise Refused(f"The result of {', '.join(behind)} has records that the callset does not have, or has them in another order")

    def judge(self, record, said):
        """Add a candidate if there is a reason to. Return the line of the record for the annotated callset."""
        effects = said.get("vep", {}).get("transcripts", ())
        states = [(tool, *tool.state(record, tool.name in said)) for tool in self.tools]
        vep = next(((state, why) for tool, state, why in states if tool.name == "vep"), ("not_run", "This pipeline has no VEP."))
        known = said.get("known_variants", {})
        candidate = Candidate(record.id, (self.order[record.contig], record.position), record, frequencies=self.frequencies(record, known), clinvar=known.get("clinvar", []))
        for effect in effects:
            candidate.genes.setdefault(effect["gene_id"], Gene(effect["gene_id"])).transcripts.append(effect)
        reasons = [*self.effects(record, candidate, vep), *self.clinvar(candidate), *self.module_findings(record), *self.statements(candidate, said)]
        extra = {"GENE": [self.knowledge.name_of(gene) for gene in candidate.genes], "CONSEQUENCE": sorted({term for effect in effects for term in effect["consequences"]}),
                 "HGVS": [hgvs for gene in candidate.genes.values() for hgvs in self.names_of_change(gene)],
                 "FREQUENCIES": ["/".join(str("." if entry[name] is None else entry[name]) for name in ("database", "state", "count", "number")) for entry in candidate.frequencies],
                 "CLINVAR": [f"{entry['id']}/{entry['classification']}" for entry in candidate.clinvar],
                 "NOT_LOOKED_AT": [f"{tool.name}/{state}" for tool, state, why in states if why]}
        if reasons:
            self.complete(record, candidate, reasons, states)
            place = f"\0{record.id}\0"
        else:
            if vep[0] == "not_run" and record.kind == "small":
                why = "effect_unknown"
            else:
                why = "no_effect" if effects else "no_gene"
            self.not_ranked[why] += 1
            place = f"NOT_RANKED={why}"
        fields = record.line.rstrip("\n").split("\t")
        fields[7] = ";".join([fields[7], *(f"{name}={','.join(map(as_info, values))}" for name, values in extra.items() if values), place])
        return "\t".join(fields) + "\n"

    def frequencies(self, record, known):
        """What each database says. The summary has what holds for every record of a class about which the tool says nothing else."""
        stated = {entry["database"]: entry for entry in known.get("frequencies", ())}
        summary = next((tool.summary for tool in self.tools if tool.name == "known_variants"), None)
        usual = {entry["database"]: entry for entry in summary["unless_stated"].get(record.kind, ())} if summary else {}
        return [*(usual | stated).values()]

    def effects(self, record, candidate, vep):
        """The reasons from the effect on each gene. Each belongs to a gene, except for an unknown effect."""
        structural = record.kind != "small"
        if structural and not candidate.genes:
            # VEP leaves some structural variants out, and one without a word from it can still touch a gene.
            for gene in self.knowledge.touched_by(record):
                candidate.genes[gene] = Gene(gene)
        unknown = vep[0] in ("not_given", "no_answer") or vep[0] == "not_run" and structural and bool(candidate.genes)
        if unknown:
            yield self.reason("effect_unknown", f"VEP did not judge this variant: {vep[1]}", "vep")
        worth = self.options["consequences"]
        for gene in candidate.genes.values():
            effects = [(worth[term], term, effect) for effect in gene.transcripts for term in effect["consequences"] if term in worth]
            if effects:
                points, term, effect = max(effects, key=lambda item: item[0])
                gene.hit = points > 0
                reason = self.reason("consequence", f"{term} in {effect['gene_name']}, transcript {effect['transcript_id']}", "vep", gene.id, points)
            elif structural:
                reason = self.reason("structural_in_gene", f"It touches {self.knowledge.name_of(gene.id)}", "vep" if gene.transcripts else "integration", gene.id)
                gene.hit = reason["points"] > 0 or unknown
            else:
                continue
            gene.reasons.append(reason)
            yield reason

    def clinvar(self, candidate):
        for entry in candidate.clinvar:
            words = re.split("[/|,]", entry["classification"].lower().replace("_", " "))
            similar = "A similar variant" if entry["rule"] == "similar" else "This variant"
            text = f"{similar} is in ClinVar as {entry['classification'].replace('_', ' ')} ({entry['review'].replace('_', ' ')}), ID {entry['id']}"
            rule = None
            if words[0].startswith("conflicting"):
                if "pathogenic" in re.split("[^a-z]+", (entry["conflicting"] or "").lower()):
                    rule = "clinvar_conflicting"
            elif any(word.strip() in ("pathogenic", "likely pathogenic") for word in words):
                rule = "clinvar_pathogenic"
            elif all(word.strip() in ("benign", "likely benign") for word in words):
                rule = "clinvar_benign"
            if rule:
                candidate.reasons.append(self.reason(rule, text, "clinvar_vcf"))
                if rule != "clinvar_benign":  # A benign variant is no candidate for this reason alone.
                    for gene in candidate.genes.values():
                        gene.hit = True
                    yield candidate.reasons[-1]

    def module_findings(self, record):
        for name in record.listed("FINDINGS"):
            if name in self.by_finding:
                yield self.module_reason(self.by_finding[name])

    def module_reason(self, found):
        module, _, finding = found
        worth = self.options["findings"]
        return self.reason("module_finding", finding["summary"], module["module"], points=worth.get(finding["kind"], worth["other"]))

    def statements(self, candidate, said):
        for tool in ("annotsv", "exomiser", "svanna"):
            for statement in said.get(tool, {}).get("statements", ()):
                rule = None
                if statement["name"] == "acmg_class":
                    rule = "annotsv_pathogenic" if statement["value"] >= 4 else "annotsv_benign" if statement["value"] in (1, 2) else None
                elif statement["value"] <= self.options["top_places"]:
                    rule = f"{tool}_top"
                if not rule:
                    continue
                genes = self.knowledge.named(statement["gene_name"]) if statement["gene_name"] else [None]
                for gene in genes:
                    reason = self.reason(rule, statement["text"], tool, gene)
                    if gene:
                        candidate.genes.setdefault(gene, Gene(gene)).reasons.append(reason)
                    else:
                        candidate.reasons.append(reason)
                    if rule != "annotsv_benign":
                        yield reason

    def complete(self, record, candidate, reasons, states):
        """What is only worth knowing about a candidate."""
        candidate.reasons += [reason for reason in reasons if reason["gene"] is None and reason not in candidate.reasons]
        candidate.tools = [self.tool_entry(tool, state, why, record) for tool, state, why in states]
        candidate.reasons += self.frequency_reasons(candidate)
        if record.tier != "PASS":
            known = self.options["why_check"]
            why = "; ".join(known.get(name, f"{name}, which this version cannot explain") for name in record.listed("WHY_CHECK")) or "it gives no reason"
            candidate.reasons.append(self.reason("check", f"The callset is not sure about it: {why}", "integration"))
        self.gene_reasons(candidate)
        self.candidates[candidate.id] = candidate

    def tool_entry(self, tool, state, why, record):
        genotype, assumed = record.genotype_for_tools if tool.summary and tool.summary["reads_genotypes"] and state != "not_given" else (None, False)
        return {"tool": tool.name, "state": state, "reason": why, "genotype": genotype, "genotype_is_assumed": assumed}

    def frequency_reasons(self, candidate):
        found = [entry for entry in candidate.frequencies if entry["state"] == "found" and (entry["number"] or 0) >= self.options["min_number"]]
        if found:
            most = max(found, key=lambda entry: entry["share"])
            rule = next((rule for rule in ("common", "frequent") if most["share"] > self.options[f"{rule}_share"]), None)
            if rule:
                candidate.frequent = True
                yield self.reason(rule, f"{most['database']} ({most['reads']} reads) has it in {most['count']:,} of {most['number']:,} {most['unit']} ({most['share']:.2%})", most["database"])
        states = {entry["state"] for entry in candidate.frequencies}
        if "not_found" in states and not states & {"found", "doubtful"}:
            names = [entry["database"] for entry in candidate.frequencies if entry["state"] == "not_found"]
            yield self.reason("never_seen", f"{', '.join(names)} judged the place, and {'does' if len(names) == 1 else 'do'} not have it", names[0])

    def gene_reasons(self, candidate):
        """The reasons that a gene of the referral gives. They never make a candidate of a variant without another reason."""
        terms = [term for term in self.knowledge.terms if term["used"]]
        for gene in candidate.genes.values():
            name = self.knowledge.name_of(gene.id)
            if self.knowledge.panel_genes and gene.id in self.knowledge.panel_genes:
                gene.reasons.append(self.reason("panel_gene", f"{name} is in the gene panel of the referral", "gene_panels", gene.id))
            if terms and (linked := {term["used"] for term in terms} & self.knowledge.linked.get(name, set())):
                titles = [f"{term['name']} ({term['used']})" for term in terms if term["used"] in linked]
                points = max(1, round(self.points["hpo_gene"] * len(titles) / len(terms))) if self.points["hpo_gene"] > 0 else self.points["hpo_gene"]
                gene.reasons.append(self.reason("hpo_gene", f"{name} has a known link to {len(titles)} of {len(terms)} HPO terms: {', '.join(titles)}", "hpo_genes", gene.id, points))

    # The findings that are no variants

    def read_findings(self):
        for number, (module, locus, finding) in enumerate(self.by_finding.values()):
            if finding["records"]:
                continue  # They are in the callset, and have the finding there.
            places = finding["regions"] or locus["regions"]
            place = (self.order.get(places[0]["chromosome"], len(self.order)), places[0]["start"] + 1) if places else (len(self.order), number)
            candidate = Candidate(finding["id"], place, finding={
                "module": module["module"], "locus": locus["name"], "title": locus["title"], "kind": finding["kind"], "summary": finding["summary"], "regions": finding["regions"],
                "confirm": finding["confirm"], "limitations": module["limitations"]})
            candidate.reasons.append(self.module_reason((module, locus, finding)))
            for gene in (gene for name in locus["genes"] for gene in self.knowledge.named(name)):
                candidate.genes[gene] = Gene(gene, hit=candidate.reasons[0]["points"] > 0)
            self.gene_reasons(candidate)
            self.candidates[candidate.id] = candidate

    # Two hits in one gene

    def link_partners(self):
        hits = defaultdict(list)
        for candidate in self.candidates.values():
            for gene in candidate.genes.values():
                if gene.hit and not candidate.frequent:
                    hits[gene.id].append((candidate, gene))
        for of_gene in hits.values():
            for candidate, gene in of_gene:
                gene.partners = [partner for other, _ in of_gene if other is not candidate and (partner := partner_of(candidate, other))]
        for candidate in self.candidates.values():
            for gene in candidate.genes.values():
                phases = {partner["phase"] for partner in gene.partners}
                name = self.knowledge.name_of(gene.id)
                if "other_copy" in phases:
                    others = [partner["id"] for partner in gene.partners if partner["phase"] == "other_copy"]
                    gene.reasons.append(self.reason("other_copy", f"The other copy of {name} has {', '.join(others)}", "integration", gene.id))
                elif gene.hit and candidate.record and candidate.record.info["ZYGOSITY"] in ON_EVERY_COPY:
                    gene.reasons.append(self.reason("every_copy", f"Every copy of {name} has it: {candidate.record.info['ZYGOSITY'].replace('_', ' ')}", "integration", gene.id))
                if "unknown" in phases and "other_copy" not in phases:
                    others = [partner["id"] for partner in gene.partners if partner["phase"] == "unknown"]
                    gene.reasons.append(self.reason("maybe_other_copy", f"{name} also has {', '.join(others)}. Nobody knows whether {'it is' if len(others) == 1 else 'they are'} on the other copy",
                                                    "integration", gene.id))

    # The results

    def ranked(self):
        found = sorted(self.candidates.values(), key=lambda candidate: (-candidate.points, candidate.place, candidate.id))
        ranked, rank = [], 0
        for number, candidate in enumerate(found, 1):
            if not ranked or ranked[-1][1].points != candidate.points:
                rank = number
            ranked.append((rank, candidate))
        return ranked

    def names_of_change(self, gene):
        for effect in self.chosen(gene):
            if effect["hgvsc"]:
                yield "/".join([effect["gene_name"], f"{effect['transcript_id']}:{effect['hgvsc']}", effect["hgvsp"] or "."])
                return

    def chosen(self, gene):
        """The transcripts to show, in the order of their choice. A worse effect in another transcript is there too, because its points count."""
        worth = self.options["consequences"]

        def points(effect):
            return max((worth[term] for term in effect["consequences"] if term in worth), default=None)

        chosen = [effect for choice in ("mane_select", "mane_plus_clinical") for effect in gene.transcripts if effect["choice"] == choice]
        chosen = chosen or [effect for effect in gene.transcripts if effect["choice"] == "canonical"]
        best = max((points(effect) for effect in chosen if points(effect) is not None), default=None)
        others = [effect for effect in gene.transcripts if effect not in chosen]
        worst = max(others, key=lambda effect: -10**6 if points(effect) is None else points(effect), default=None)
        if worst and (not chosen or points(worst) is not None and (best is None or points(worst) > best)):
            chosen.append(worst | {"choice": "most_severe"})
        return chosen


def partner_of(candidate, other):
    """What is known about two candidates in one gene. None if they are the same event, or if there is no other copy to hit."""
    if candidate.record is None or other.record is None:
        finding = candidate if candidate.record is None else other
        return {"id": other.id, "phase": "unknown", "text": f"{finding.id} is a finding, and nothing says on which copy it is."}
    ours, theirs = candidate.record, other.record
    if other.id in ours.listed("SAME_EVENT") or candidate.id in theirs.listed("SAME_EVENT") or ours.contig != theirs.contig:
        return None
    if not {ours.info["EXPECTED_COPIES"], theirs.info["EXPECTED_COPIES"]}.isdisjoint(("0", "1", "many")):
        return None
    for inside, deletion in ((ours, theirs), (theirs, ours)):
        if deletion.id in inside.listed("IN_DELETION") and inside.info["ZYGOSITY"] in ("hemizygous", "homozygous_or_hemizygous"):
            return {"id": other.id, "phase": "other_copy", "text": f"{inside.id} is seen inside of the deletion {deletion.id}, so it is on the copy without the deletion."}
    if any(record.info["ZYGOSITY"] in ON_EVERY_COPY for record in (ours, theirs)):
        return None  # One of them needs no second hit.
    fields = [record.sample for record in (ours, theirs)]
    sets = [sample.get("PS", ".") for sample in fields]
    sides = [sample["GT"] if re.fullmatch(r"0\|1|1\|0", sample["GT"]) else None for sample in fields]
    if None in sides or "." in sets:
        unphased = [record.id for record, side, block in zip((ours, theirs), sides, sets) if side is None or block == "."]
        return {"id": other.id, "phase": "unknown", "text": f"{' and '.join(unphased)} {'has' if len(unphased) == 1 else 'have'} no phase."}
    if sets[0] != sets[1]:
        return {"id": other.id, "phase": "unknown", "text": f"They are in different phase sets, {sets[0]} and {sets[1]}."}
    phase = "same_copy" if sides[0] == sides[1] else "other_copy"
    return {"id": other.id, "phase": phase, "text": f"Both are in the phase set {sets[0]}, as {sides[0]} and {sides[1]}."}


def as_info(value):
    """A value for the INFO field of a VCF file, where some characters have a meaning."""
    return re.sub(r"\s+", "_", str(value).replace("%", "%25").replace(";", "%3B").replace("=", "%3D").replace(",", "%2C"))


def sorted_reasons(reasons):
    return sorted(reasons, key=lambda reason: -reason["points"])


def write_candidates(ranked, ranking):
    with open("candidates.jsonl", "w") as output:
        for rank, candidate in ranked:
            best = candidate.best
            document = {
                "id": candidate.id, "kind": "variant" if candidate.record else "finding", "rank": rank, "points": candidate.points, "gene": best and best.id,
                "reasons": sorted_reasons(candidate.reasons + (best.reasons if best else [])), "variant": candidate.record and variant(candidate.record), "finding": candidate.finding,
                "genes": [gene_entry(gene, ranking) for gene in sorted(candidate.genes.values(), key=lambda gene: (gene is not best, -gene.points))],
                "frequencies": candidate.frequencies, "clinvar": candidate.clinvar, "tools": candidate.tools}
            output.write(json.dumps(document, ensure_ascii=False, allow_nan=False) + "\n")


def variant(record):
    sample, info = record.sample, record.info
    return {
        "contig": record.contig, "position": record.position, "end": record.end, "reference": record.ref if len(record.ref) <= LONG else None,
        "alternative": record.alt if len(record.alt) <= LONG or record.symbolic else None, "class": record.kind, "type": record.type, "length": record.length, "tier": record.tier,
        "why_check": record.listed("WHY_CHECK"), "zygosity": info["ZYGOSITY"], "expected_copies": info["EXPECTED_COPIES"], "share": float(info["SHARE"]) if "SHARE" in info else None,
        "genotype": sample["GT"], "phase_set": sample["PS"] if sample.get("PS", ".") != "." else None,
        **{name.lower(): record.listed(name) for name in ("IN_DELETION", "IN_DUPLICATION", "SAME_EVENT", "MODULES", "FINDINGS", "CONFIRM")}}


def gene_entry(gene, ranking):
    knowledge = ranking.knowledge
    name = knowledge.name_of(gene.id)
    if gene.transcripts and gene.id not in knowledge.genes:
        name = gene.transcripts[0]["gene_name"]
    fields = "transcript_id", "choice", "consequences", "hgvsc", "hgvsp", "hgvs_offset", "exon", "intron"
    used = {term["used"] for term in knowledge.terms if term["used"]}
    return {
        "gene_id": gene.id, "gene_name": name, "points": gene.points, "reasons": sorted_reasons(gene.reasons),
        "in_panel": None if knowledge.panel_genes is None else gene.id in knowledge.panel_genes, "hpo_terms": sorted(knowledge.linked.get(name, ())) if used else None,
        "inheritance": None if knowledge.inheritance is None else sorted(knowledge.inheritance.get(name, ())),
        "transcripts": [{key: effect[key] for key in fields} for effect in ranking.chosen(gene)], "partners": gene.partners, "looked_at": knowledge.looked_at(gene.id)}


def write_variants(ranked):
    """The rank of a candidate is only known at the end, so its place in the file is filled now."""
    places = {candidate.id: f"RANK={rank};POINTS={candidate.points}" for rank, candidate in ranked if candidate.record}
    with decompressed("unranked.vcf.gz") as lines, compressed("annotated.vcf.gz") as output:
        for line in lines:
            if "\0" in line:
                before, name, after = line.split("\0")
                line = before + places[name] + after
            output.write(line)


def write_ranking(options, ranking, knowledge):
    variants = sum(candidate.record is not None for candidate in ranking.candidates.values())
    not_used = []

    def missing(what, text, name=None):
        not_used.append({"what": what, "name": name, "text": text})

    if not knowledge.terms:
        missing("hpo_terms", "The referral has no HPO terms, so no gene has points for the symptoms of the patient.")
    elif lost := [term for term in knowledge.terms if term["problem"]]:
        missing("hpo_terms", " ".join(f"{term['given']}: {term['problem']}" for term in lost))
    if not knowledge.panel:
        missing("gene_panel", "The referral names no gene panel, so no gene has points for it.")
    elif knowledge.panel["problem"]:
        missing("gene_panel", knowledge.panel["problem"])
    elif lost := knowledge.panel["genes_not_found"]:
        missing("gene_panel", f"The annotation does not have these genes of the panel, so nobody looked for candidates there: {', '.join(lost)}.")
    for tool in ranking.tools:
        if tool.why_not is not None:
            missing("tool", tool.why_not, tool.name)
    ran = {tool.name for tool in ranking.tools if tool.why_not is None}
    databases = [database | {"used": database["used"] and (database["used_by"] in ran or database["used_by"] == "candidate_ranking")} for database in options["databases"]]
    for database in databases:
        if not database["used"] and database["used_by"] in {*ran, "candidate_ranking"}:
            missing("database", f"The reference bundle has no {database['name']}.", database["name"])
        if not database["used"]:
            database |= {"version": None, "note": database["note"] or "It was not used."}
    if knowledge.panel_genes is not None:
        found = defaultdict(int)
        for candidate in ranking.candidates.values():
            for gene in candidate.genes:
                found[gene] += 1
        knowledge.panel["genes"] = [panel_entry(knowledge.genes[gene], found[gene]) for gene in sorted(knowledge.panel_genes, key=lambda gene: knowledge.genes[gene]["gene_name"])]
    rules = [{"rule": rule, "case": None, "points": points, "text": options["rules"][rule]} for rule, points in options["points"].items()]
    rules += [{"rule": rule, "case": case, "points": points, "text": options["rules"][rule]}
              for rule, cases in (("consequence", options["consequences"]), ("module_finding", options["findings"])) for case, points in cases.items()]
    document = {
        "schema_version": 1, "sample": options["sample"], "records": ranking.records, "candidates": {"variant": variants, "finding": len(ranking.candidates) - variants}, "not_ranked": ranking.not_ranked,
        "tools": [tool_summary(tool) for tool in ranking.tools], "databases": databases, "hpo_terms": knowledge.terms, "gene_panel": knowledge.panel, "not_used": not_used, "rules": rules,
        "limits": {name: options[name] for name in ("frequent_share", "common_share", "min_number", "top_places")}, "limitations": LIMITATIONS}
    if ranking.records != variants + sum(ranking.not_ranked.values()):
        raise RuntimeError("The numbers of the records do not add up")
    Path("ranking.json").write_text(json.dumps(document, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def panel_entry(row, candidates):
    gaps = [{"question": question, "answered_share": float(row[f"{question}_share"]), "reasons": [name for name in row[f"{question}_reasons"].split(",") if name != "."]}
            for question in CLASSES if row[question] != "yes"]
    return {"gene_id": row["gene_id"], "gene_name": row["gene_name"], "candidates": candidates, "looked_at": not gaps, "not_looked_at": gaps}


def tool_summary(tool):
    entry = {"tool": tool.name, "ran": tool.why_not is None, "why_not": tool.why_not, "version": None, "given": None, "annotated": None, "nothing": None, "left_out": [], "limitations": []}
    if tool.summary:
        entry |= {name: tool.summary[name] for name in ("version", "given", "annotated", "nothing", "limitations")}
        entry["left_out"] = [{name: left[name] for name in ("state", "reason", "records")} for left in tool.summary["left_out"]]
    return entry


run(main)
