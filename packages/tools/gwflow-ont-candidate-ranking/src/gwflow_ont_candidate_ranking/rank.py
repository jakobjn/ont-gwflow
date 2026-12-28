"""Rank the variants and findings of one sample. Every place has its reasons, and every record that is no candidate says why."""

import csv
from collections import defaultdict
from dataclasses import dataclass, field
from itertools import repeat

LONG = 100  # Longer alleles are only in the callset.
CLASSES = "small", "structural", "copy_number"
ONE_COPY = {"0", "1"}  # Where a gene has no other copy, unless a duplication adds one
LIMITATIONS = [
    "The points and the limits are provisional. The laboratory has not validated them, so the rank is an order for reading and no classification.",
    "No tool here judges a change of the splicing deep in an intron, or a change of an enhancer or of another regulatory element. Such variants are only in annotated.vcf.gz.",
    "A variant in an exon of a gene without a protein, or in an untranslated region, is a candidate only if it is rare and its gene is in the panel of the referral or has a link to one of its HPO terms, or for "
    "another reason such as ClinVar. All others are only in annotated.vcf.gz. No tool here can tell what such a variant does.",
    "Two candidates in one gene are only on different copies for sure if the phase between them is right. The weakest link of the phase in the gene is beside them.",
    "The points do not depend on the share of the molecules of chrM or of the cells with the variant.",
    "The files of the databases do not say where their makers could look. So a variant that is in none of them is not known to be rare, above all in a sequence that the genome has several times.",
    "VEP judges each variant alone. Two variants in one codon are marked. Two insertions or deletions in one gene that keep the reading frame together are not noticed.",
]

# These are too many in each genome to look at all of them. VEP uses the words for an RNA also for the side transcripts of a gene with a protein, where they say nothing.
IN_AN_RNA = {"non_coding_transcript_exon_variant", "mature_miRNA_variant"}
ONLY_IN_THE_QUESTION = IN_AN_RNA | {"5_prime_UTR_variant", "3_prime_UTR_variant"}

WITHOUT_PARENTS = "The ranking does not know the parents or other relatives, so a new variant looks like an inherited one."


def main(options):
    knowledge = Knowledge(options)
    ranking = Ranking(options, knowledge)
    with compressed("unranked.vcf.gz") as output:
        ranking.read_callset(output)
    ranking.link_codons()
    ranking.read_findings()
    ranking.link_partners()
    ranking.explain_single_hits()
    ranked = ranking.ranked()
    write_candidates(ranked, ranking)
    write_variants(ranked, ranking.left_out)
    write_ranking(options, ranking, knowledge)
    versions = {"python": sys.version.split()[0], "htslib": subprocess.run(["bgzip", "--version"], capture_output=True, text=True, check=True).stdout.split()[2]}
    Path("versions.json").write_text(json.dumps(versions, indent=2) + "\n")


class Knowledge:
    """What is known about genes: whether somebody looked at each, the panel, and the links to HPO terms."""

    def __init__(self, options):
        with open("genes.tsv", newline="") as rows:
            self.genes = {without_version(row["gene_id"]): row for row in csv.DictReader(rows, delimiter="\t")}
        self.by_name, self.places = defaultdict(list), defaultdict(list)
        for key, row in self.genes.items():
            self.by_name[row["gene_name"]].append(key)
            self.places[row["contig"]].append((int(row["start"]), int(row["end"]), key))
        for places in self.places.values():
            places.sort()
        referral = json.loads(Path("referral.json").read_text())
        self.files = options["files"]
        self.by_number, self.by_other_name = self._read_names()
        self.panel, self.panel_genes = self._read_panel(referral["gene_panel"])
        self.terms, self.linked, self.inheritance = self._read_terms(referral["hpo_terms"])

    def named(self, name):
        """The genes with a name, with an ID in any version, or with a name that HGNC has or had for them. Empty if the annotation does not know it."""
        key = without_version(name)
        return self.by_name.get(name) or ([key] if key in self.genes else self.by_other_name.get(name, []))

    def _read_names(self):
        """The genes by their NCBI number, and by the names that the annotation does not use, from the table of HGNC."""
        if "gene_names" not in self.files:
            return {}, {}
        by_number, owners = {}, defaultdict(list)
        with open("gene_names.txt", newline="", encoding="utf-8") as rows:
            table = csv.DictReader(rows, delimiter="\t")
            if not {"symbol", "prev_symbol", "entrez_id", "ensembl_gene_id"} <= {*table.fieldnames}:
                raise Refused("gene_names.txt has other columns than expected")
            for row in table:
                genes = [row["ensembl_gene_id"]] if row["ensembl_gene_id"] in self.genes else self.by_name.get(row["symbol"], [])
                by_number[row["entrez_id"]] = genes
                for name in (row["symbol"], *filter(None, row["prev_symbol"].split("|"))):
                    owners[name].append(genes)
        # Two genes can have had the same name. Then it says nothing.
        return by_number, {name: genes[0] for name, genes in owners.items() if len(genes) == 1 and genes[0]}

    def touched_by(self, record):
        """The genes with a base that a structural variant removes, copies, or turns around, or with one of its ends."""
        if record.type in ("INS", "BND"):
            places = [(record.contig, record.position - 1, record.position)]
            if mate := mate_of(record):
                contig, position = mate
                places.append((contig, position - 1, position))
        else:
            places = [(record.contig, record.start, max(record.end, record.start + 1))]
        return [key for contig, start, end in places for first, last, key in self.places.get(contig, ()) if first < end and start < last]

    def has(self, key, contig, position):
        """Whether a gene has this base."""
        row = self.genes.get(key)
        return row is not None and row["contig"] == contig and int(row["start"]) < position <= int(row["end"])

    def in_question(self, key):
        """Whether the gene is in the panel of the referral, or has a link to one of its HPO terms."""
        return key in (self.panel_genes or ()) or bool((self.linked or {}).get(key))

    def has_protein(self, key):
        return key not in self.genes or self.genes[key]["gene_type"] == "protein_coding"

    def looked_at(self, key):
        row = self.genes.get(key)
        return row and {name: row[name] for name in (*CLASSES, "phase")} | {"phase_weakest_link": None if row["phase_weakest_link"] == "." else row["phase_weakest_link"]}

    def gaps(self, key):
        """The questions about a gene without an answer for all of its bases."""
        row = self.genes[key]
        return [{"question": question, "answered_share": float(row[f"{question}_share"]), "reasons": [name for name in row[f"{question}_reasons"].split(",") if name != "."]}
                for question in CLASSES if row[question] != "yes"]

    def gaps_as_text(self, key):
        if key not in self.genes:
            return "Nobody knows whether its bases were judged."
        gaps = [(f"{100 * (1 - gap['answered_share']):.3g}%", f"for {gap['question'].replace('_', '-')} variants") for gap in self.gaps(key)]
        if not gaps:
            return "All of its bases were judged."
        (share, question), *others = gaps
        return ", and ".join([f"Nobody could judge {share} of its bases {question}", *(" ".join(gap) for gap in others)]) + "."

    def _read_panel(self, name):
        if name is None:
            return None, None
        panel = {"name": name, "used": False, "problem": None, "genes": [], "genes_not_found": []}
        if "gene_panels" not in self.files:
            panel["problem"] = "The reference bundle has no gene_panels, so nobody knows which genes the panel has."
            return panel, None
        with open("gene_panels.tsv", newline="") as rows:
            wanted = sorted({row["gene"] for row in csv.DictReader(rows, delimiter="\t") if row["panel"] == name})
        if not wanted:
            panel["problem"] = "The gene_panels of the reference bundle has no panel with this name."
            return panel, None
        panel |= {"used": True, "genes_not_found": [item for item in wanted if not self.named(item)]}
        return panel, {key: item for item in wanted for key in self.named(item)}

    def _read_terms(self, given):
        """What became of each term, the terms of each gene, and how the diseases of each gene are inherited."""
        terms = [{"given": term, "used": None, "name": None, "genes": 0, "genes_not_found": [], "problem": None} for term in given]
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
        linked, inheritance, found, lost = defaultdict(set), defaultdict(set), defaultdict(set), defaultdict(set)
        with open("phenotype_to_genes.txt", encoding="utf-8") as lines:
            columns = next(lines).rstrip("\n").split("\t")
            if columns[:4] != ["hpo_id", "hpo_name", "ncbi_gene_id", "gene_symbol"]:
                raise Refused("phenotype_to_genes.txt has other columns than expected")
            for line in lines:
                term, name, number, symbol, _ = line.split("\t", 4)
                inherited = name.endswith(" inheritance") and name not in ("Mode of inheritance", "Mendelian inheritance", "Non-Mendelian inheritance")
                if not inherited and term not in wanted:
                    continue
                genes = self.by_number.get(number) or self.named(symbol)
                for gene in genes:
                    if inherited:
                        inheritance[gene].add(name.removesuffix(" inheritance"))
                    else:
                        linked[gene].add(term)
                if term in wanted:
                    (found if genes else lost)[term].add(symbol)
                    for entry in wanted[term]:
                        entry["name"] = entry["name"] or name
        for term in terms:
            term["genes"], term["genes_not_found"] = len(found[term["used"]]), sorted(lost[term["used"]])
            if not term["problem"] and not term["genes"]:
                term["problem"] = "No gene of the annotation has a known link to the term." if term["genes_not_found"] else "No gene has a known link to the term."
                term["used"] = None
        return terms, linked, inheritance


class Parents:
    """What the parents say about each record. They say nothing if none was compared, and a comparison that the laboratory withholds looks the same."""

    def __init__(self, given):
        document = json.loads(Path("family.json").read_text()) if given else {"text": None, "parents": [], "limitations": []}
        self.compared = [parent["parent"] for parent in document["parents"] if parent["compared"]]
        self.limitations = document["limitations"]
        reasons = [parent["reason"]["text"] for parent in document["parents"] if parent["reason"]]
        self.missing = " ".join(reasons) or (None if self.compared else document["text"])

    def answers(self):
        """The ID of one record after the other with its answers. origins.vcf.gz has the records of the callset in the same order."""
        if not self.compared:
            yield from repeat((None, None))
        with decompressed("origins.vcf.gz") as lines:
            for line in lines:
                if not line.startswith("#"):
                    fields = line.rstrip("\n").split("\t")
                    yield fields[2], dict(item.partition("=")[::2] for item in fields[7].split(";"))


def why_new(answers):
    said = []
    for parent in ("mother", "father"):
        answer, reads = answers[parent.upper()], answers.get(f"{parent.upper()}_READS")
        if answer == "no_copy":
            said.append(f"the {parent} gives no copy of this place")
        elif reads:
            _, reference, _ = map(int, reads.split(","))
            said.append(f"the {parent} has {reference} {'read' if reference == 1 else 'reads'} like the reference and none that shows it")
        else:
            said.append(f"the {parent} does not have it")
    return f"It can be new: {', and '.join(said)}. This is no proof"


def without_version(gene):
    """ENSG00000182378.15_PAR_Y is ENSG00000182378_PAR_Y. VEP and the annotation of the callset can have different versions of a gene."""
    return re.sub(r"\.[0-9]+", "", gene, count=1)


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


def mate_of(record):
    """The contig and the position of the other side of a junction. None for every other record."""
    mate = record.type == "BND" and re.search(r"[][](.+):([0-9]+)[][]", record.alt)
    return (mate[1], int(mate[2])) if mate else None


@dataclass
class Gene:
    """What a candidate does to one gene."""

    key: str  # The ID without its version
    id: str
    name: str
    copies: str | None = None  # Of the gene in this sample, as in genes.tsv
    transcripts: list = field(default_factory=list)
    reasons: list = field(default_factory=list)
    partners: list = field(default_factory=list)
    left_out: list = field(default_factory=list)
    same_codon: list = field(default_factory=list)
    one_hit: str | None = None
    hit: bool = False  # Whether the candidate can disturb this gene, so that a second one matters

    @property
    def points(self):
        return sum(reason["points"] for reason in self.reasons)


@dataclass
class Candidate:
    id: str
    place: tuple
    record: Record | None = None
    parents: dict | None = None  # The fields of its record in origins.vcf.gz
    finding: dict | None = None
    reasons: list = field(default_factory=list)
    genes: dict = field(default_factory=dict)
    frequencies: list = field(default_factory=list)
    clinvar: list = field(default_factory=list)
    tools: list = field(default_factory=list)
    frequent: bool = False
    vouched: bool = False  # Whether ClinVar or a module says that it matters
    excused: bool = False  # Whether ClinVar has criteria for calling it pathogenic, so that its frequency is no argument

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
        # The points of each consequence, in a gene of the question that makes a protein or only an RNA, and in every other gene
        self.worth = {genes: {term: number for term, number in options["consequences"].items() if term not in without}
                      for genes, without in (("rna", ()), ("protein", IN_AN_RNA), ("elsewhere", ONLY_IN_THE_QUESTION))}
        self.candidates, self.records = {}, 0
        self.not_ranked = dict.fromkeys(("no_effect", "no_gene", "effect_unknown"), 0)
        self.order = {}
        self.pending = {}  # The calls in a codon that are candidates only if another call changes the same one
        self.left_out = {}  # What became of the pending ones that are no candidates
        self.codons = defaultdict(list)
        self.unknown_genes = {}
        self.duplications = defaultdict(list)  # The records of each contig, in any tier and also from the read depth
        self.other_calls = defaultdict(lambda: [0, 0])  # The calls in each gene that are no candidates, and how many of them are frequent
        self.tools = [Tool(name, why_not) for name, why_not in options["tools"].items()]
        self.parents = Parents(options["family"])
        self.findings = json.loads(Path("findings.json").read_text())
        self.by_finding = {finding["id"]: (module, locus, finding) for module in self.findings["modules"] for locus in module["loci"] for finding in locus["findings"] or ()}

    def reason(self, rule, text, source, gene=None, points=None):
        return {"rule": rule, "points": self.points[rule] if points is None else points, "source": source, "gene": gene and gene.id, "text": text}

    def touch(self, candidate, gene, name=None):
        """The entry of the candidate for a gene, by its ID in any version."""
        key = without_version(gene)
        if key not in candidate.genes:
            row = self.knowledge.genes.get(key)
            if row is None:
                self.unknown_genes[key] = {"gene_id": gene, "gene_name": name or gene}
                row = self.unknown_genes[key] | {"copies": None}
            candidate.genes[key] = Gene(key, row["gene_id"], row["gene_name"], row["copies"])
        return candidate.genes[key]

    # The records of the callset

    def read_callset(self, output):
        streams = [(tool, stream, next(stream, None)) for tool in self.tools for stream in [tool.lines()]]
        answers = self.parents.answers()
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
                name, of_parents = next(answers, ("", None))
                if name not in (None, record.id):
                    raise Refused("The result about the parents has other records than the callset")
                output.write(self.judge(record, said, of_parents))
        if self.parents.compared and next(answers, None):
            raise Refused("The result about the parents has other records than the callset")
        if behind := [tool.name for tool, _, following in streams if following]:
            raise Refused(f"The result of {', '.join(behind)} has records that the callset does not have, or has them in another order")

    def judge(self, record, said, of_parents):
        """Add a candidate if there is a reason to. Return the line of the record for the annotated callset."""
        if record.type == "DUP":
            self.duplications[record.contig].append(record)
        effects = said.get("vep", {}).get("transcripts", ())
        states = [(tool, *tool.state(record, tool.name in said)) for tool in self.tools]
        vep = next(((state, why) for tool, state, why in states if tool.name == "vep"), ("not_run", "This pipeline has no VEP."))
        known = said.get("known_variants", {})
        candidate = Candidate(record.id, (self.order[record.contig], record.position), record, of_parents, frequencies=self.frequencies(record, known), clinvar=known.get("clinvar", []))
        for effect in effects:
            self.touch(candidate, effect["gene_id"], effect["gene_name"]).transcripts.append(effect)
        reasons = [*self.effects(record, candidate, vep), *self.clinvar(candidate), *self.module_findings(candidate), *self.statements(candidate, said)]
        extra = {"GENE": [gene.name for gene in candidate.genes.values()], "CONSEQUENCE": sorted({term for effect in effects for term in effect["consequences"]}),
                 "HGVS": [hgvs for gene in candidate.genes.values() for hgvs in self.names_of_change(gene)],
                 "FREQUENCIES": ["/".join(str("." if entry[name] is None else entry[name]) for name in ("database", "state", "count", "number")) for entry in candidate.frequencies],
                 "CLINVAR": [f"{entry['id']}/{entry['classification']}" for entry in candidate.clinvar],
                 "NOT_LOOKED_AT": [f"{tool.name}/{state}" for tool, state, why in states if why]}
        in_codon = record.kind == "small" and self.note_codons(candidate)
        if vep[0] == "not_run" and record.kind == "small":
            why = "effect_unknown"
        else:
            why = "no_effect" if effects else "no_gene"
        place = f"\0{record.id}\0"
        if reasons:
            self.complete(candidate, reasons, states)
        elif in_codon:
            self.pending[record.id] = candidate, states, why
        else:
            self.leave_out(candidate, why)
            place = f"NOT_RANKED={why}"
        fields = record.line.rstrip("\n").split("\t")
        fields[7] = ";".join([fields[7], *(f"{name}={','.join(map(as_info, values))}" for name, values in extra.items() if values), place])
        return "\t".join(fields) + "\n"

    def leave_out(self, candidate, why):
        self.not_ranked[why] += 1
        frequent = self.too_frequent(candidate) is not None
        for key in candidate.genes:
            self.other_calls[key][0] += 1
            self.other_calls[key][1] += frequent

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
                self.touch(candidate, gene)
        unknown = vep[0] in ("not_given", "no_answer") or vep[0] == "not_run" and structural and bool(candidate.genes)
        if unknown:
            yield self.reason("effect_unknown", f"VEP did not judge this variant: {vep[1]}", "vep")
        rare = self.too_frequent(candidate) is None
        for gene in candidate.genes.values():
            worth = self.worth_in(gene) if rare else self.worth["elsewhere"]
            effects = [(worth[term], term, effect) for effect in gene.transcripts for term in effect["consequences"] if term in worth]
            if effects:
                points, term, effect = max(effects, key=lambda item: item[0])
                gene.hit = points > 0
                reason = self.reason("consequence", f"{term} in {effect['gene_name']}, transcript {effect['transcript_id']}", "vep", gene, points)
            elif structural:
                reason = self.reason("structural_in_gene", f"It touches {gene.name}", "vep" if gene.transcripts else "integration", gene)
                gene.hit = reason["points"] > 0 or unknown
            else:
                continue
            gene.reasons.append(reason)
            yield reason

    def worth_in(self, gene):
        """The points of each consequence that is a reason to look at a variant of this gene."""
        if not self.knowledge.in_question(gene.key):
            return self.worth["elsewhere"]
        return self.worth["protein" if self.knowledge.has_protein(gene.key) else "rna"]

    def clinvar(self, candidate):
        for entry in candidate.clinvar:
            words = re.split("[/|,]", entry["classification"].lower().replace("_", " "))
            similar = "A similar variant" if entry["rule"] == "similar" else "This variant"
            review = entry["review"].replace("_", " ")
            text = f"{similar} is in ClinVar as {entry['classification'].replace('_', ' ')} ({review}), ID {entry['id']}"
            rule = None
            if words[0].startswith("conflicting"):
                if "pathogenic" in re.split("[^a-z]+", (entry["conflicting"] or "").lower()):
                    rule = "clinvar_conflicting"
            elif any(word.strip() in ("pathogenic", "likely pathogenic", "established risk allele") for word in words):
                rule = "clinvar_pathogenic"
                candidate.excused |= not review.startswith("no ")  # Such as "no assertion criteria provided"
            elif all(word.strip() in ("benign", "likely benign") for word in words):
                rule = "clinvar_benign"
            if rule:
                candidate.reasons.append(self.reason(rule, text, "clinvar_vcf"))
                if rule != "clinvar_benign":  # A benign variant is no candidate for this reason alone.
                    candidate.vouched = True
                    for gene in candidate.genes.values():
                        gene.hit = True
                    yield candidate.reasons[-1]

    def module_findings(self, candidate):
        for name in candidate.record.listed("FINDINGS"):
            if name in self.by_finding:
                reason = self.module_reason(self.by_finding[name])
                candidate.vouched |= reason["points"] > 0
                yield reason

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
                if statement["gene_name"]:
                    genes = [self.touch(candidate, gene) for gene in self.knowledge.named(statement["gene_name"]) or [statement["gene_name"]]]
                else:
                    genes = [None]
                for gene in genes:
                    reason = self.reason(rule, statement["text"], tool, gene)
                    (gene or candidate).reasons.append(reason)
                    if rule != "annotsv_benign":
                        yield reason

    def complete(self, candidate, reasons, states):
        """What is only worth knowing about a candidate."""
        record = candidate.record
        candidate.reasons += [reason for reason in reasons if reason["gene"] is None and reason not in candidate.reasons]
        candidate.tools = [self.tool_entry(tool, state, why, record) for tool, state, why in states]
        candidate.reasons += self.frequency_reasons(candidate)
        if record.tier != "PASS":
            known = self.options["why_check"]
            why = "; ".join(known.get(name, f"{name}, which this version cannot explain") for name in record.listed("WHY_CHECK")) or "it gives no reason"
            candidate.reasons.append(self.reason("check", f"The callset is not sure about it: {why}", "integration"))
        if candidate.parents and candidate.parents["ORIGIN"] == "new":
            candidate.reasons.append(self.reason("new", why_new(candidate.parents), "inheritance"))
        self.gene_reasons(candidate)
        self.candidates[candidate.id] = candidate

    def tool_entry(self, tool, state, why, record):
        genotype, assumed = record.genotype_for_tools if tool.summary and tool.summary["reads_genotypes"] and state != "not_given" else (None, False)
        return {"tool": tool.name, "state": state, "reason": why, "genotype": genotype, "genotype_is_assumed": assumed}

    def too_frequent(self, candidate):
        """The limit that the frequency is above, and what the database says. None if it is above neither, or if nobody knows it."""
        found = [entry for entry in candidate.frequencies if entry["state"] == "found" and (entry["number"] or 0) >= self.options["min_number"]]
        most = max(found, key=lambda entry: entry["share"], default=None)
        rule = next((rule for rule in ("common", "frequent") if most and most["share"] > self.options[f"{rule}_share"]), None)
        return rule and (rule, most)

    def frequency_reasons(self, candidate):
        if above := self.too_frequent(candidate):
            rule, most = above
            candidate.frequent = True
            text = f"{most['database']} ({most['reads']} reads) has it in {most['count']:,} of {most['number']:,} {most['unit']} ({most['share']:.2%})"
            if candidate.excused:
                text += ". It takes no points, because ClinVar has criteria for calling it pathogenic"
            yield self.reason(rule, text, most["database"], points=0 if candidate.excused else None)
        states = {entry["state"] for entry in candidate.frequencies}
        hard = {"module", "never_assessed"} & {*candidate.record.listed("WHY_CHECK")}
        if "not_found" in states and not states & {"found", "doubtful"} and not hard:
            names = [entry["database"] for entry in candidate.frequencies if entry["state"] == "not_found"]
            one = len(names) == 1
            yield self.reason("never_seen", f"{', '.join(names)} {'does' if one else 'do'} not have it. Nobody says whether {'it' if one else 'they'} could look at this place", names[0])

    def gene_reasons(self, candidate):
        """The reasons that a gene of the referral gives. They never make a candidate of a variant without another reason."""
        terms = [term for term in self.knowledge.terms if term["used"]]
        for gene in candidate.genes.values():
            if self.knowledge.panel_genes and gene.key in self.knowledge.panel_genes:
                gene.reasons.append(self.reason("panel_gene", f"{gene.name} is in the gene panel of the referral", "gene_panels", gene))
            if terms and (linked := self.knowledge.linked.get(gene.key)):
                titles = [f"{term['name']} ({term['used']})" for term in terms if term["used"] in linked]
                points = max(1, round(self.points["hpo_gene"] * len(titles) / len(terms))) if self.points["hpo_gene"] > 0 else self.points["hpo_gene"]
                gene.reasons.append(self.reason("hpo_gene", f"{gene.name} has a known link to {len(titles)} of {len(terms)} HPO terms: {', '.join(titles)}", "hpo_genes", gene, points))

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
            candidate.vouched = candidate.reasons[0]["points"] > 0
            for gene in (gene for name in locus["genes"] for gene in self.knowledge.named(name) or [name]):
                self.touch(candidate, gene).hit = candidate.vouched
            self.gene_reasons(candidate)
            self.candidates[candidate.id] = candidate

    # Two variants in one codon

    def note_codons(self, candidate):
        """Remember the amino acids that a small variant changes in each transcript. Return whether there are any."""
        found = False
        for gene in candidate.genes.values():
            for effect in gene.transcripts:
                if numbers := [int(number) for number in re.findall("[0-9]+", effect["protein_position"] or "")]:
                    found = True
                    for place in range(numbers[0], numbers[-1] + 1):
                        self.codons[effect["transcript_id"], place].append((candidate, gene))
        return found

    def link_codons(self):
        """Say which calls change the same codon on the same copy, or perhaps on the same one. Both are candidates then, also if each of them alone changes nothing."""
        for places in self.codons.values():
            for candidate, gene in places:
                for other, _ in places:
                    if other is candidate or other.id in [entry["id"] for entry in gene.same_codon]:
                        continue
                    beside = self.copies_of(candidate, other, *self.phase_in_codon(candidate.record, other.record))
                    if beside["phase"] != "other_copy":
                        gene.same_codon.append(beside)
        for name, (candidate, states, why) in self.pending.items():
            if any(gene.same_codon for gene in candidate.genes.values()):
                self.complete(candidate, [], states)
            else:
                self.leave_out(candidate, why)
                self.left_out[name] = why
        for candidate in self.candidates.values():
            for gene in candidate.genes.values():
                if gene.same_codon:
                    others = [entry["id"] for entry in gene.same_codon]
                    gene.reasons.append(self.reason("same_codon", f"{', '.join(others)} {'changes' if len(others) == 1 else 'change'} the same codon of {gene.name}. "
                                                    "VEP judged each of them alone, and together they can have another effect", "vep", gene))

    def phase_in_codon(self, *records):
        if everywhere := [record.id for record in records if record.info["ZYGOSITY"] in ON_EVERY_COPY]:
            return "same_copy", f"{' and '.join(everywhere)} {'is' if len(everywhere) == 1 else 'are'} on every copy."
        return phase_between(*records, self.duplications_at(*records))

    # Two hits in one gene

    def is_at_mate(self, record, gene):
        """Whether a gene is at the other side of a junction than the one that the record has. A junction is one record, at the side that comes first in the reference."""
        mate = mate_of(record)
        return mate is not None and self.knowledge.has(gene.key, *mate) and not self.knowledge.has(gene.key, record.contig, record.position)

    def zygosity_in(self, record, gene):
        """The zygosity of a record in a gene. The other side of a junction can have another number of copies, such as the only chrX of a man."""
        zygosity, expected = record.info["ZYGOSITY"], record.info["EXPECTED_COPIES"]
        if not self.is_at_mate(record, gene) or expected == gene.copies:
            return zygosity
        on_one_copy = zygosity == "hemizygous" or (zygosity == "heterozygous" and expected == "2")
        if on_one_copy and gene.copies == "1":
            return "hemizygous"
        if on_one_copy and gene.copies in ("2", "3"):
            return "heterozygous"
        return "unknown"

    def duplications_at(self, *records, gene=None):
        """The IDs of the duplications that have at least a part of one of these records. A duplication is not in itself. Of a junction, the side at the gene counts."""
        found = set()
        for record in records:
            contig, start, end = record.contig, record.start, record.end
            if gene and self.is_at_mate(record, gene):
                contig, start = mate_of(record)
                end = start
            same_event = {record.id, *record.listed("SAME_EVENT")}
            for duplication in self.duplications[contig]:
                if duplication.start < end and start <= duplication.end and duplication.id not in same_event:
                    found.add(duplication.id)
        return sorted(found)

    def copies_of(self, candidate, other, reads_say, text):
        """The entry about the other one of two candidates: whether both are on the same copy, and who says so. If the reads and the parents contradict each other, nobody knows it."""
        parents_say = None
        if self.parents.compared:
            copies = [one.parents and one.parents.get("COPY") for one in (candidate, other)]
            if None in copies:
                parents_say = "unknown"
            elif "both" in copies or copies[0] == copies[1]:
                parents_say = "same_copy"
            else:
                parents_say = "other_copy"
        phase = reads_say
        if parents_say in ("same_copy", "other_copy"):
            places = {"mother": "on the copy from the mother", "father": "on the copy from the father", "both": "on both copies"}
            text += f" By the parents, {candidate.id} is {places[copies[0]]}, and {other.id} is {places[copies[1]]}."
            if reads_say == "unknown":
                phase = parents_say
            elif reads_say != parents_say:
                phase, text = "unknown", f"The reads and the parents contradict each other. {text}"
        return {"id": other.id, "phase": phase, "reads_say": reads_say, "parents_say": parents_say, "text": text}

    def partner_of(self, candidate, other, gene):
        """What is known about two candidates in one gene. None if they are the same event, or if there is no other copy to hit."""
        records = [one.record for one in (candidate, other) if one.record]
        duplications = self.duplications_at(*records, gene=gene)
        copies = {gene.copies, *(record.info["EXPECTED_COPIES"] for record in records if not self.is_at_mate(record, gene))}
        if "many" in copies or (copies & ONE_COPY and not duplications):
            return None
        if len(records) == 2:
            ours, theirs = records
            if other.id in ours.listed("SAME_EVENT") or candidate.id in theirs.listed("SAME_EVENT"):
                return None
            for inside, deletion in ((ours, theirs), (theirs, ours)):
                if deletion.id in inside.listed("IN_DELETION") and inside.info["ZYGOSITY"] in ("hemizygous", "homozygous_or_hemizygous"):
                    return self.copies_of(candidate, other, "other_copy", f"{inside.id} is seen inside of the deletion {deletion.id}, so it is on the copy without the deletion.")
        if any(self.zygosity_in(record, gene) in ON_EVERY_COPY for record in records):
            return None  # One of them needs no second hit.
        if len(records) < 2:
            finding = candidate if candidate.record is None else other
            return self.copies_of(candidate, other, "unknown", f"{finding.id} is a finding, and nothing says on which copy it is.")
        return self.copies_of(candidate, other, *phase_between(ours, theirs, duplications))

    def link_partners(self):
        hits = defaultdict(list)
        for candidate in self.candidates.values():
            for gene in candidate.genes.values():
                if gene.hit:
                    hits[gene.key].append((candidate, gene))
        for of_gene in hits.values():
            for candidate, gene in of_gene:
                for other, _ in of_gene:
                    if other is candidate or not (partner := self.partner_of(candidate, other, gene)):
                        continue
                    if any(one.frequent and not one.vouched for one in (candidate, other)):
                        gene.left_out.append(other.id)
                    else:
                        gene.partners.append(partner)
        for candidate in self.candidates.values():
            for gene in candidate.genes.values():
                by_phase = {phase: [partner["id"] for partner in gene.partners if partner["phase"] == phase] for phase in ("other_copy", "unknown")}
                if others := by_phase["other_copy"]:
                    by_reads = any(partner["reads_say"] == "other_copy" for partner in gene.partners if partner["phase"] == "other_copy")
                    gene.reasons.append(self.reason("other_copy", f"The other copy of {gene.name} has {', '.join(others)}", "integration" if by_reads else "inheritance", gene))
                elif gene.hit and candidate.record and (zygosity := self.zygosity_in(candidate.record, gene)) in ON_EVERY_COPY:
                    gene.reasons.append(self.reason("every_copy", f"Every copy of {gene.name} has it: {zygosity.replace('_', ' ')}", "integration", gene))
                elif others := by_phase["unknown"]:
                    gene.reasons.append(self.reason("maybe_other_copy", f"{gene.name} also has {', '.join(others)}. Nobody knows whether {'it is' if len(others) == 1 else 'they are'} on the other copy",
                                                    "integration", gene))

    def explain_single_hits(self):
        """For a recessive gene with a single hit, say where the second one could be. It is often a call that is no candidate, or nobody looked at its place."""
        for candidate in self.candidates.values():
            for gene in candidate.genes.values():
                if candidate.record and self.zygosity_in(candidate.record, gene) != "heterozygous":
                    continue
                recessive = any("recessive" in name for name in (self.knowledge.inheritance or {}).get(gene.key, ()))
                if not (recessive and gene.hit) or gene.copies in {*ONE_COPY, "many"} or any(partner["phase"] != "same_copy" for partner in gene.partners):
                    continue
                parts = [f"A disease of {gene.name} is recessive, and no other candidate can be on the other copy."]
                if gene.left_out:
                    parts.append(f"{', '.join(gene.left_out)} {'was' if len(gene.left_out) == 1 else 'were'} not compared, because of the frequency.")
                parts += [self.other_calls_as_text(gene), self.knowledge.gaps_as_text(gene.key)]
                gene.one_hit = " ".join(parts)

    def calls_beside(self, gene):
        """The calls in the gene that are no candidates. None if VEP did not run, because nobody knows the genes of a small variant then."""
        tools = {tool.name: tool for tool in self.tools}
        if tools["vep"].summary is None:
            return None
        calls, frequent = self.other_calls[gene.key]
        return {"calls": calls, "not_frequent": None if tools["known_variants"].summary is None else calls - frequent}

    def other_calls_as_text(self, gene):
        beside = self.calls_beside(gene)
        if beside is None:
            return "Nobody knows which other calls are in the gene, because VEP did not run."
        calls, rare = beside["calls"], beside["not_frequent"]
        if not calls:
            return "No other call is in the gene."
        text = f"{calls:,} more {'call in the gene is no candidate' if calls == 1 else 'calls in the gene are no candidates'}"
        return f"{text}." if rare is None else f"{text}, and {rare:,} of them {'is' if rare == 1 else 'are'} not frequent."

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
        worth = self.worth_in(gene)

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


def phase_between(ours, theirs, duplications):
    """Whether two records that are not on every copy are on the same one by the callset, and why. A phase knows two sides, so it cannot tell three copies apart."""
    phase, text = phase_by_sets(ours, theirs, duplications)
    if theirs.id not in ours.listed("OTHER_COPY"):
        return phase, text
    genotype = "A caller has both in one genotype, as two alleles of the same place"
    if phase == "same_copy":
        return "unknown", f"{genotype}, so they would be on different copies. But the phase says something else. {text}"
    return "other_copy", f"{genotype}, so they are on different copies."


def phase_by_sets(ours, theirs, duplications):
    if duplications:
        return "unknown", f"{'A duplication has' if len(duplications) == 1 else 'Duplications have'} a part of them ({', '.join(duplications)}), so there can be more copies than the phase expects."
    fields = [record.sample for record in (ours, theirs)]
    sets = [sample.get("PS", ".") for sample in fields]
    sides = [sample["GT"] if re.fullmatch(r"0\|1|1\|0", sample["GT"]) else None for sample in fields]
    if None in sides or "." in sets:
        unphased = [record.id for record, side, block in zip((ours, theirs), sides, sets) if side is None or block == "."]
        return "unknown", f"{' and '.join(unphased)} {'has' if len(unphased) == 1 else 'have'} no phase."
    if ours.contig != theirs.contig:
        return "unknown", "They are on different chromosomes, and a phase holds for one."
    if sets[0] != sets[1]:
        return "unknown", f"They are in different phase sets, {sets[0]} and {sets[1]}."
    return "same_copy" if sides[0] == sides[1] else "other_copy", f"Both are in the phase set {sets[0]}, as {sides[0]} and {sides[1]}."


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
                "parents": candidate.parents and what_the_parents_say(candidate.parents),
                "genes": [gene_entry(gene, ranking) for gene in sorted(candidate.genes.values(), key=lambda gene: (gene is not best, -gene.points))],
                "frequencies": candidate.frequencies, "clinvar": candidate.clinvar, "tools": candidate.tools}
            output.write(json.dumps(document, ensure_ascii=False, allow_nan=False) + "\n")


def what_the_parents_say(answers):
    return {"origin": answers["ORIGIN"], "mother": answers["MOTHER"], "father": answers["FATHER"], "notes": [note for note in answers.get("PARENT_NOTES", "").split(",") if note],
            "copy": answers.get("COPY"), "copy_by": answers.get("COPY_BY")}


def variant(record):
    sample, info = record.sample, record.info
    return {
        "contig": record.contig, "position": record.position, "end": record.written_end, "reference": record.ref if len(record.ref) <= LONG else None,
        "alternative": record.alt if len(record.alt) <= LONG or record.symbolic else None, "class": record.kind, "type": record.written_type, "duplicated": record.duplicated, "length": record.length, "tier": record.tier,
        "why_check": record.listed("WHY_CHECK"), "zygosity": info["ZYGOSITY"], "expected_copies": info["EXPECTED_COPIES"], "share": float(info["SHARE"]) if "SHARE" in info else None,
        "genotype": sample["GT"], "phase_set": sample["PS"] if sample.get("PS", ".") != "." else None,
        **{name.lower(): record.listed(name) for name in ("IN_DELETION", "IN_DUPLICATION", "SAME_EVENT", "MODULES", "FINDINGS", "CONFIRM")}}


def gene_entry(gene, ranking):
    knowledge = ranking.knowledge
    fields = "transcript_id", "choice", "consequences", "hgvsc", "hgvsp", "hgvs_offset", "exon", "intron", "protein_position"
    used = any(term["used"] for term in knowledge.terms)
    return {
        "gene_id": gene.id, "gene_name": gene.name, "points": gene.points, "reasons": sorted_reasons(gene.reasons),
        "in_panel": None if knowledge.panel_genes is None else gene.key in knowledge.panel_genes, "hpo_terms": sorted(knowledge.linked.get(gene.key, ())) if used else None,
        "inheritance": None if knowledge.inheritance is None else sorted(knowledge.inheritance.get(gene.key, ())),
        "transcripts": [{key: effect[key] for key in fields} for effect in ranking.chosen(gene)], "same_codon": gene.same_codon, "partners": gene.partners, "partners_left_out": gene.left_out,
        "one_hit": gene.one_hit, "other_calls": ranking.calls_beside(gene), "looked_at": knowledge.looked_at(gene.key)}


def write_variants(ranked, left_out):
    """The rank of a candidate is only known at the end, so its place in the file is filled now."""
    places = {candidate.id: f"RANK={rank};POINTS={candidate.points}" for rank, candidate in ranked if candidate.record}
    places |= {name: f"NOT_RANKED={why}" for name, why in left_out.items()}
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
    if strangers := sorted({name for term in knowledge.terms for name in term["genes_not_found"]}):
        missing("hpo_terms", f"The annotation does not know these genes of the HPO terms, so no candidate has points for them: {', '.join(strangers)}.")
    if not knowledge.panel:
        missing("gene_panel", "The referral names no gene panel, so no gene has points for it.")
    elif knowledge.panel["problem"]:
        missing("gene_panel", knowledge.panel["problem"])
    elif lost := knowledge.panel["genes_not_found"]:
        missing("gene_panel", f"The annotation does not have these genes of the panel, so nobody looked for candidates there: {', '.join(lost)}.")
    strangers = sorted(ranking.unknown_genes.values(), key=lambda gene: gene["gene_name"])
    if strangers:
        missing("genes", "The annotation of the callset does not have these genes of the tools or of the modules, so nobody knows whether they were looked at, and their panel and HPO terms are unknown: "
                f"{', '.join(gene['gene_name'] for gene in strangers)}.")
    parents = ranking.parents
    if parents.missing:
        missing("parents", parents.missing)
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
        knowledge.panel["genes"] = [panel_entry(knowledge, key, found[key]) for key in sorted(knowledge.panel_genes, key=lambda key: knowledge.genes[key]["gene_name"])]
    rules = [{"rule": rule, "case": None, "points": points, "text": options["rules"][rule]} for rule, points in options["points"].items()]
    rules += [{"rule": rule, "case": case, "points": points, "text": options["rules"][rule]}
              for rule, cases in (("consequence", options["consequences"]), ("module_finding", options["findings"])) for case, points in cases.items()]
    document = {
        "schema_version": 3, "sample": options["sample"], "records": ranking.records, "candidates": {"variant": variants, "finding": len(ranking.candidates) - variants}, "not_ranked": ranking.not_ranked,
        "tools": [tool_summary(tool) for tool in ranking.tools], "databases": databases, "hpo_terms": knowledge.terms, "gene_panel": knowledge.panel,
        "parents": {"compared": parents.compared, "limitations": parents.limitations} if parents.compared else None, "genes_not_found": strangers,
        "not_used": not_used, "rules": rules,
        "limits": {name: options[name] for name in ("frequent_share", "common_share", "min_number", "top_places")},
        "limitations": LIMITATIONS if parents.compared else [*LIMITATIONS, WITHOUT_PARENTS]}
    if ranking.records != variants + sum(ranking.not_ranked.values()):
        raise RuntimeError("The numbers of the records do not add up")
    Path("ranking.json").write_text(json.dumps(document, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def panel_entry(knowledge, key, candidates):
    row, gaps = knowledge.genes[key], knowledge.gaps(key)
    return {"given": knowledge.panel_genes[key], "gene_id": row["gene_id"], "gene_name": row["gene_name"], "candidates": candidates, "looked_at": not gaps, "not_looked_at": gaps}


def tool_summary(tool):
    entry = {"tool": tool.name, "ran": tool.why_not is None, "why_not": tool.why_not, "version": None, "given": None, "annotated": None, "nothing": None, "left_out": [], "limitations": []}
    if tool.summary:
        entry |= {name: tool.summary[name] for name in ("version", "given", "annotated", "nothing", "limitations")}
        entry["left_out"] = [{name: left[name] for name in ("state", "reason", "records")} for left in tool.summary["left_out"]]
    return entry


run(main)
