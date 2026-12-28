"""Put everything that was found in one sample into one callset, and list what nobody could judge.

It reads the phased callset, the mosaic callset, the documents of the read depth, the karyotype, and every module, the tables of the phase, and uncovered.tsv.gz of cover.py. It writes
integrated.vcf.gz, findings.json, unanswered.bed.gz, callable.bed.gz, genes.tsv, metrics.json, and versions.json.

The callset is read twice. The first time finds the few records that others depend on: deletions, duplications, regions in conflict, and those that a module names.
"""

import gzip
import platform
import re
from bisect import bisect_right
from collections import Counter, defaultdict, namedtuple
from dataclasses import dataclass, field
from functools import cache
from itertools import groupby
from pathlib import Path

MITOCHONDRION = "chrM"
MANY = "many"  # Copies of the mitochondrial genome
STRUCTURAL_LENGTH = 50
EVERYTHING = "small", "structural", "copy_number"
ON_COPIES = "homozygous", "heterozygous", "hemizygous"  # What a genotype says that fits the number of copies
UNSURE = "conflict", "not_compared"  # Values of MERGE that the tiers keep as `check`
MATE = re.compile(r"[\[\]](.+):([0-9]+)[\[\]]")
LIMITATIONS = [
    "A structural variant can be missed where reads cover the genome, above all in repeats. The files name only the places without a read that DeepVariant can use, because no caller of structural variants says where it could look.",
    "A region that is there more than once in the genome can have a wrong call that passes, or lack a call. Only the regions that are listed as never assessed are known for this.",
    "On the only copy of chrX or chrY, DeepVariant leaves out a small variant that fewer than about 70% of the reads have. That is so for one in a part of the cells, and it can be so for an insertion or a deletion in a long run of one base. Such a place still counts as judged.",
    "An insertion is only known to be a duplication if it is a second copy of the bases beside it. A copy from another place of the genome is an insertion here, and nothing says so.",
    "The read depth shows only deletions and duplications that are many bins long, and only their approximate ends.",
    "The number of copies of a chromosome is that of the whole chromosome in most cells. A change in a part of the cells makes it unclear, or stays unseen.",
]
Gap = namedtuple("Gap", "start end question reason source text")


def main(options):
    genome = Genome(options["sample"])
    modules = Modules(options, genome)
    rules = Rules(options["confirm"])
    survey = Survey(genome, modules)
    for record in genome.records():
        survey.look_at(record)
    added = modules.settle(survey)
    tiers = Tiers(options, genome, modules, survey, rules)
    write_callset(options, genome, tiers, added)
    modules.write(genome, rules)
    write_places(options, genome, modules, survey)
    write_metrics(genome, tiers)


# --- The sample ---


class Genome:
    """The contigs of the callsets, and how many copies of each part of them the sample has."""

    def __init__(self, sample):
        self.header = read_header("phased.vcf.gz", sample)
        self.mosaic_header = read_header("mosaic.vcf.gz", sample)
        self.lengths = {}
        for line in self.header:
            if line.startswith("##contig=<ID="):
                name, _, rest = line.removeprefix("##contig=<ID=").partition(",length=")
                self.lengths[name] = int(re.match("[0-9]+", rest)[0])
        self.order = {name: number for number, name in enumerate(self.lengths)}
        self.karyotype = read_document("karyotype.json")
        self.copies = {row["chromosome"]: row["whole_copies"] for row in self.karyotype["chromosomes"]}
        sexes = self.karyotype["sex_chromosomes"]
        known = sexes != "not_confident"
        # Nothing is assumed about one sex chromosome if the other one is unclear. A pseudoautosomal region has a copy on each of them.
        self.copies |= {"chrX": sexes.count("X") if known else None, "chrY": sexes.count("Y") if known else None}
        self.shared_copies = len(sexes) if known else None
        self.shared = {}
        if self.lengths.keys() & {"chrX", "chrY"}:
            with open("par.bed") as lines:
                for line in lines:
                    if line.strip() and not line.startswith("#"):
                        name, start, end = line.split("\t")[:3]
                        self.shared.setdefault(name, []).append((int(start), int(end)))
        self.counts = Counter()

    def copies_at(self, contig, position):
        """A number, MANY, or None if it is unclear."""
        if contig == MITOCHONDRION:
            return MANY
        if any(start <= position < end for start, end in self.shared.get(contig, ())):
            return self.shared_copies
        return self.copies.get(contig)

    def parts(self, contig):
        """The parts of a contig with their number of copies, as (start, end, copies)."""
        length = self.lengths[contig]
        borders = sorted({0, length, *(min(place, length) for region in self.shared.get(contig, ()) for place in region)})
        return [(start, end, self.copies_at(contig, start)) for start, end in zip(borders, borders[1:])]

    def records(self, added=()):
        """Every record of the callsets, and those that are added to them, in the order of the genome."""
        others = [Record(fields, self.order) for fields in read_records("mosaic.vcf.gz")]
        self.counts = Counter(mosaic=len(others), added=len(added))
        others = sorted([*others, *added], key=lambda record: record.place, reverse=True)
        last = (0, 0)
        for fields in read_records("phased.vcf.gz"):
            record = Record(fields, self.order)
            if record.place < last:
                raise Refused("The phased callset is not sorted")
            last = record.place
            self.counts["phased"] += 1
            while others and others[-1].place <= last:
                yield others.pop()
            yield record
        yield from reversed(others)


def read_document(path):
    document = json.loads(Path(path).read_text())
    if document["schema_version"] != 1:
        raise Refused(f"{path} has a schema version that this Task does not know")
    return document


def read_header(path, sample):
    header = []
    with decompressed(path, text=True) as lines:
        for line in lines:
            if not line.startswith("#"):
                break
            header.append(line)
    if not header or header[-1].rstrip("\n").split("\t")[9:] != [sample]:
        raise Refused(f"{path} is not of this sample alone")
    return header


def read_records(path):
    with decompressed(path, text=True) as lines:
        for line in lines:
            if line[0] != "#":
                yield line.rstrip("\n").split("\t")


class Record:
    """A line of a callset. `start` and `end` are what it changes, as in BED. Both are the same for an insertion and for a breakend. `copied` has the bases of which an insertion is a second copy."""

    __slots__ = "fields", "place", "kind", "start", "end", "copied", "mosaic"

    def __init__(self, fields, order):
        self.fields = fields
        contig, position, _, reference, alternative, _, tier, info = fields[:8]
        try:
            self.place = order[contig], int(position)
        except KeyError:
            raise Refused("A callset has a contig that the phased callset does not name") from None
        self.mosaic = tier.startswith("MOSAIC")
        position = int(position)
        self.kind = self.copied = None
        if "SVTYPE=" in info:
            values = info_of(info)
            self.kind = values["SVTYPE"]
            if "DUPLICATED" in values:
                first, last = map(int, values["DUPLICATED"].split(","))
                self.copied = first - 1, last
            self.start, self.end = position, int(values.get("END", position)) if self.kind not in ("INS", "BND") else position
        elif len(reference) == len(alternative):
            self.start, self.end = position - 1, position - 1 + len(reference)
        else:  # The base before the change is not changed.
            self.start, self.end = position, position - 1 + len(reference)
            if abs(len(reference) - len(alternative)) >= STRUCTURAL_LENGTH:
                self.kind = "DEL" if len(reference) > len(alternative) else "INS"

    @property
    def name(self):
        return self.fields[2]

    @property
    def genotype(self):
        return self.fields[9].partition(":")[0]

    @property
    def variant_class(self):
        if self.kind is None:
            return "small"
        return "copy_number" if self.name.startswith("depth_") else "structural"

    def places(self):
        """Where the record is: what it changes, and also the other side of a breakend, and the bases that are there twice."""
        yield self.fields[0], self.start, max(self.end, self.start + 1)
        if self.copied:
            yield self.fields[0], *self.copied
        if self.kind == "BND" and (mate := MATE.search(self.fields[4])):
            yield mate[1], max(int(mate[2]) - 1, 0), max(int(mate[2]), 1)


def info_of(text):
    return dict(item.partition("=")[::2] for item in text.split(";"))


def info_text(info):
    return ";".join(f"{key}={value}" if value != "" else key for key, value in info.items())


def alleles_of(genotype):
    return genotype.replace("|", "/").split("/")


@cache
def genotype_for(genotype, copies):
    """The genotype for this number of copies, and its zygosity."""
    alleles = sorted(alleles_of(genotype))
    if copies == MANY:
        return "/".join(alleles), "mitochondrial"
    if copies is None and {*alleles} == {"1"}:
        return "/".join(alleles), "no_other_allele"
    if copies is None or "1" not in alleles:
        return "/".join(alleles), "unknown"
    if copies == 0 or copies == 1 and {*alleles} != {"1"}:
        return "/".join(alleles), "contradiction"
    if {*alleles} == {"1"}:
        return "/".join("1" * copies), "homozygous" if copies > 1 else "hemizygous"
    # Nobody knows whether one copy has it or more, so the others are open.
    alleles = [min(set(alleles) - {"1"}, default="."), "1", *"." * (copies - 2)] if copies > 2 else alleles
    return "/".join(alleles), "heterozygous"


def shows_no_other_allele(info):
    """Whether every caller with a statement has the variant, and nothing else. kanpig counts the copies of a structural variant that others called."""
    callers = {*info["CALLERS"].split(","), "kanpig"}
    for statement in info.get("GENOTYPES", "").split(","):
        caller, genotype = (statement.split(":") + [""])[:2]
        alleles = {*alleles_of(genotype)}
        if caller not in callers or len(alleles) > 1 or alleles & {"0", ".", ""}:
            return False
    return True


# --- What the records say about each other ---


@dataclass
class Event:
    """A deletion or a duplication, and what it means for the variants inside. `most_left` is the largest number of copies that a deletion can leave, or None if it is unclear."""

    record: Record
    most_left: int | None
    same_event: frozenset
    calls_against: int = 0  # The small variants inside that do not fit into a deletion, and those that do
    calls_for: int = 0
    passes: bool = False

    def __post_init__(self):
        self.is_deletion = self.record.kind == "DEL"
        self.start, self.end = self.record.copied or (self.record.start, self.record.end)
        contig, _ = self.record.place
        self.place = contig, self.start

    def contains(self, record):
        start, end = record.start, record.end
        if record.name == self.record.name or record.name in self.same_event:
            return False
        return self.start < start < self.end if start == end else self.start <= start and end <= self.end


class Sweep:
    """The events that can contain a record, if the records come in the order of the genome."""

    def __init__(self, events=()):
        self.waiting, self.open = sorted(events, key=lambda event: event.place)[::-1], []

    def add(self, event):
        self.open.append(event)

    def containing(self, record):
        while self.waiting and self.waiting[-1].place <= record.place:
            self.open.append(self.waiting.pop())
        if not self.open:
            return ()
        contig, position = record.place
        self.open = [event for event in self.open if event.place[0] == contig and event.end >= position]
        return [event for event in self.open if event.contains(record)]


class Survey:
    """What the first look at the records finds."""

    def __init__(self, genome, modules):
        self.genome, self.modules = genome, modules
        self.events, self.sweep = [], Sweep()
        self.conflicts = {}

    def look_at(self, record):
        fields = record.fields
        self.modules.compare(record)
        if fields[6] == "check" and ("MERGE=conflict" in fields[7] or "MERGE=not_compared" in fields[7]):
            self.add_conflict(record)
        if not record.mosaic and (record.copied or record.kind in ("DEL", "DUP") and record.end > record.start):
            self.add_event(record)
        elif self.sweep.open and record.kind is None and fields[6] == "PASS":
            self.compare_with_deletions(record)

    def compare_with_deletions(self, record):
        """Count what a call says about the deletions around it, if nothing else speaks against the call."""
        deletions = [event for event in self.sweep.containing(record) if event.most_left in (0, 1)]
        if not deletions or self.modules.at(record):
            return
        _, zygosity = genotype_for(record.genotype, self.genome.copies_at(record.fields[0], record.start))
        for event in deletions if zygosity in ON_COPIES else ():
            if event.most_left == 1 and zygosity != "heterozygous":
                event.calls_for += 1
            else:
                event.calls_against += 1

    def add_event(self, record):
        fields = record.fields
        copies = self.genome.copies_at(fields[0], record.start)
        left = None
        if record.kind == "DEL" and isinstance(copies, int):
            alleles = alleles_of(genotype_for(record.genotype, copies)[0])
            left = max(copies - max(alleles.count("1"), 1), 0)
        same = frozenset(info_of(fields[7]).get("SAME_EVENT", "").split(",")) - {""}
        event = Event(record, left, same)
        self.events.append(event)
        self.sweep.add(event)

    def add_conflict(self, record):
        """Calls that were compared together have one region."""
        info = info_of(record.fields[7])
        key = record.fields[0], info.get("REGION", record.name), record.variant_class
        start, end = record.start, max(record.end, record.start + 1)
        before = self.conflicts.get(key)
        callers = dict.fromkeys(info["CALLERS"].split(","))
        if before:
            start, end, callers = min(start, before[0]), max(end, before[1]), before[3] | callers
        self.conflicts[key] = start, end, info["MERGE"], callers


# --- What the modules say ---


@dataclass
class Locus:
    """A locus of a module, with the records of the callset that its findings are about."""

    module: str
    document: dict
    records: set = field(default_factory=set)

    @property
    def name(self):
        return f"{self.module}/{self.document['name']}"

    def says(self, record):
        return "same" if record in self.records else self.document["state"]


class Modules:
    def __init__(self, options, genome):
        self.genome, self.documents, self.loci, self.max_distance = genome, {}, [], options["max_distance"]
        self.regions = defaultdict(list)  # Where a module decides, by contig, as (start, end, locus)
        self.wanted = defaultdict(list)  # The variants of the findings that can be in the callset, as finding by contig, position, and alleles
        self.met = set()  # Those of them that are in it. The phased and the mosaic callset can have the same variant.
        self.named = defaultdict(list)  # The findings that name a record of the callset, by its ID
        for name in options["modules"]:
            document = json.loads(Path(f"modules/{name}.json").read_text())
            if document["schema_version"] != options["module_schema_version"]:
                raise Refused(f"The result of {name} has a schema version that this Task does not know")
            if document["module"] != name or document["sample"] != options["sample"]:
                raise Refused(f"The result of {name} is of another module, or of another sample")
            if broken_rules(document):
                raise Refused(f"The result of {name} contradicts itself, or has a locus without a judgment")
            self.documents[name] = document
            for part in document["loci"]:
                self.add_locus(Locus(name, part))
        for regions in self.regions.values():
            regions.sort(key=lambda region: region[:2])

    def add_locus(self, locus):
        self.loci.append(locus)
        part = locus.document
        for region in part["regions"] if part["decides"] else ():
            self.regions[region["chromosome"]].append((region["start"], region["end"], locus))
        for number, finding in enumerate(part["findings"] or (), 1):
            finding |= {"id": f"{locus.name}/{number}", "records": []}
            for variant in finding.pop("variants"):
                for name in variant["records"]:
                    self.named[name].append((locus, finding))
                if not variant["records"]:
                    self.wanted[variant["chromosome"], variant["position"], variant["reference"], variant["alternative"]].append((locus, finding, variant))

    def compare(self, record):
        """Link a record with the findings that are about it."""
        fields = record.fields
        found = self.named.pop(fields[2], ()) if self.named else ()
        for locus, finding in found:
            link(locus, finding, fields[2])
        variant = (fields[0], int(fields[1]), fields[3], fields[4]) if self.wanted else None
        if variant in self.wanted:
            self.met.add(variant)
            for locus, finding, _ in self.wanted[variant]:
                link(locus, finding, fields[2])

    def settle(self, survey):
        """Make a record of each variant that only a module has, after every record was compared."""
        if self.named:
            raise Refused("A module names a record that the callset does not have")
        added, number = [], Counter()
        for found in (found for variant, found in self.wanted.items() if variant not in self.met):
            locus, _, variant = found[0]
            number[locus.module] += 1
            name = f"{locus.module}_{number[locus.module]}"
            added.append(Record(module_record(name, locus.module, variant), self.genome.order))
            for locus, finding, _ in found:
                link(locus, finding, name)
        return added

    def at(self, record):
        """The loci that decide about a record, each with whether the record only passes over it, with ends that are far away.

        A caller can place an end of a structural variant wrong. So an end that is near a region counts as inside.
        """
        distance = self.max_distance if record.kind else 0
        found = {}
        for contig, start, end in record.places():
            regions = self.regions.get(contig)
            if not regions or end + distance <= regions[0][0]:
                continue
            for first, last, locus in regions:
                if first < end + distance and start - distance < last and record.variant_class in locus.document["decides"]:
                    passes_over = record.kind is not None and start < first - distance and last + distance < end
                    found[locus.name] = locus, passes_over and found.get(locus.name, (locus, True))[1]
        return [*found.values()]

    @property
    def findings(self):
        return [finding for locus in self.loci for finding in locus.document["findings"] or ()]

    def write(self, genome, rules):
        for locus in self.loci:
            for finding in locus.document["findings"] or ():
                finding["confirm"] = rules.for_finding(locus.module)
        modules = [{name: document[name] for name in ("module", "loci", "measurements", "limitations")} for document in self.documents.values()]
        copies = [{"name": name, "copies": genome.copies[name]} for name in genome.lengths if name in genome.copies]
        if genome.shared:
            copies.append({"name": "pseudoautosomal", "copies": genome.shared_copies})
        write_document("findings.json", {
            "schema_version": 1, "sample": self.genome.header[-1].rstrip("\n").split("\t")[9], "karyotype": genome.karyotype["karyotype"], "sex_chromosomes": genome.karyotype["sex_chromosomes"],
            "copies": copies, "callers_not_run": read_document("cnvs.json")["not_assessed"], "confirmation_rules": rules.counted(), "modules": modules, "limitations": LIMITATIONS})


def link(locus, finding, record):
    locus.records.add(record)
    if record not in finding["records"]:
        finding["records"].append(record)


def module_record(name, module, variant):
    info = {}
    if variant["type"]:
        info["SVTYPE"] = variant["type"]
        if variant["end"] is not None:
            length = variant["end"] - variant["position"]
            info |= {"END": variant["end"], "SVLEN": -length if variant["type"] == "DEL" else length}
    info["CALLERS"] = module
    if variant["share"] is not None:
        info["SHARE"] = variant["share"]
    return [variant["chromosome"], str(variant["position"]), name, variant["reference"], variant["alternative"], ".", "check", info_text(info), "GT", "./."]


class Rules:
    """What another method has to confirm. A rule without a condition applies to everything."""

    def __init__(self, rules):
        self.rules = rules
        self.counts = {rule["name"]: Counter() for rule in rules}

    def for_record(self, variant_class, tier, reasons):
        found = self._matching(variant_class, tier, reasons)
        for name in found:
            self.counts[name]["records"] += 1
        return found

    @cache
    def _matching(self, variant_class, tier, reasons):
        says = {"classes": {variant_class}, "tiers": {tier}, "why_check": {*reasons}, "modules": set()}
        return [rule["name"] for rule in self.rules if all(says[name] & {*wanted} for name, wanted in rule.items() if name in says)]

    def for_finding(self, module):
        found = [rule["name"] for rule in self.rules if not rule.keys() & {"classes", "tiers", "why_check"} and module in rule.get("modules", [module])]
        for name in found:
            self.counts[name]["findings"] += 1
        return found

    def header(self):
        return [f'##CONFIRM=<ID={rule["name"]},Description="{rule["reason"]}">\n' for rule in self.rules]

    def counted(self):
        return [{"name": rule["name"], "reason": rule["reason"], "records": self.counts[rule["name"]]["records"], "findings": self.counts[rule["name"]]["findings"]} for rule in self.rules]


# --- The callset ---


class Tiers:
    """Give each record its last tier, with every reason."""

    def __init__(self, options, genome, modules, survey, rules):
        self.options, self.genome, self.modules, self.rules = options, genome, modules, rules
        self.events = {event.record.name: event for event in survey.events}
        self.settle_events(survey.events)
        self.sweep = Sweep(survey.events)
        self.counts = {name: Counter() for name in ("tiers", "why_check", "zygosity")}
        self.findings = defaultdict(list)
        for finding in modules.findings:
            for name in finding["records"]:
                self.findings[name].append(finding["id"])

    def settle_events(self, events):
        """Find which deletions pass in the end, because only these say something about other records. A longer one comes first: it can contain the others."""
        sweep = Sweep()
        for event in sorted(events, key=lambda event: (event.place, -event.end)):
            loci = self.modules.at(event.record)
            nothing_left = any(other.passes and other.most_left == 0 for other in sweep.containing(event.record))
            event.passes = not (nothing_left and self.zygosity(event.record) in ON_COPIES or self.reasons(event.record, loci))
            sweep.add(event)

    def zygosity(self, record):
        return genotype_for(record.genotype, self.genome.copies_at(record.fields[0], record.start))[1]

    def reasons(self, record, loci):
        """Every reason for the tier `check` that does not come from a deletion around the record."""
        reasons = [] if record.fields[6] == "PASS" else first_reasons(record)
        if not record.mosaic and self.zygosity(record) == "contradiction":
            reasons.append("copies")
        for locus, passes_over in loci:
            if locus.module == "never_assessed":
                reasons.append("never_assessed")
            elif not passes_over and locus.says(record.name) != "same":
                reasons.append("module")
        if (event := self.events.get(record.name)) and event.calls_against >= self.options["min_calls_against"]:
            if event.calls_against > self.options["max_share_against"] * (event.calls_against + event.calls_for):
                reasons.append("calls_against")
        return [*dict.fromkeys(reasons)]

    def judge(self, record):
        """The line of the record in the integrated callset."""
        fields = record.fields
        contig, name, info, keys, call = fields[0], fields[2], fields[7], fields[8], fields[9]
        copies = self.genome.copies_at(contig, record.start)
        loci = self.modules.at(record)
        reasons = self.reasons(record, loci)
        if record.kind and "SVTYPE=" not in info:
            end = {"END": record.end} if record.kind == "DEL" else {}
            info = info_text({"SVTYPE": record.kind, **end, "SVLEN": len(fields[4]) - len(fields[3])} | info_of(info))
        before, _, rest = call.partition(":")
        if record.mosaic:
            genotype, zygosity = "/".join(sorted(alleles_of(before))), "mosaic"
        else:
            genotype, zygosity = genotype_for(before, copies)
            if zygosity == "no_other_allele" and not shows_no_other_allele(info_of(info)):
                zygosity = "unknown"
        if copies == 2 and not record.mosaic:
            genotype = before
        elif "PS" in keys:
            info, rest = without_phase(info, keys, rest)
        extra = {"CLASS": record.variant_class, "EXPECTED_COPIES": "unclear" if copies is None else copies, "ZYGOSITY": zygosity}

        events = self.sweep.containing(record)
        if events:
            self.look_inside(record, events, extra, reasons)
        if (event := self.events.get(name)) and event.most_left in (0, 1):
            extra |= {"CALLS_AGAINST": event.calls_against, "CALLS_FOR": event.calls_for}
        if loci:
            extra["MODULES"] = ",".join(f"{locus.name}/{locus.says(name)}" for locus, _ in loci)
        if name in self.findings:
            extra["FINDINGS"] = ",".join(self.findings[name])
        return self.line(record, info, extra, reasons, ":".join([genotype, rest]) if rest else genotype)

    def look_inside(self, record, events, extra, reasons):
        deletions = [event for event in events if event.is_deletion]
        for field, found in (("IN_DELETION", deletions), ("IN_DUPLICATION", [event for event in events if not event.is_deletion])):
            if found:
                extra[field] = ",".join(event.record.name for event in found)
        zygosity = extra["ZYGOSITY"]
        if record.mosaic or zygosity not in ON_COPIES:
            return
        sure = min((event.most_left for event in deletions if event.passes and event.most_left is not None), default=None)
        unsure = min((event.most_left for event in deletions if not event.passes and event.most_left is not None), default=None)
        if sure == 0 or sure == 1 and zygosity == "heterozygous" and record.kind is None:
            extra["ZYGOSITY"] = "contradiction"
            reasons.append("deletion")
        elif sure == 1 and zygosity == "homozygous":
            extra["ZYGOSITY"] = "hemizygous"
        elif unsure in (0, 1) and zygosity == "homozygous":
            extra["ZYGOSITY"] = "homozygous_or_hemizygous"

    def line(self, record, info, extra, reasons, call):
        fields = record.fields
        tier = "check" if reasons else "PASS"
        if reasons:
            extra["WHY_CHECK"] = ",".join(reasons)
        if rules := self.rules.for_record(extra["CLASS"], tier, tuple(reasons)):
            extra["CONFIRM"] = ",".join(rules)
        if record.mosaic:
            tier = f"MOSAIC;{tier}"
        self.counts["tiers"][tier] += 1
        self.counts["zygosity"][extra["ZYGOSITY"]] += 1
        self.counts["why_check"].update(reasons)
        added = ";".join(f"{key}={value}" for key, value in extra.items())
        return "\t".join([*fields[:6], tier, f"{info};{added}" if info != "." else added, fields[8], call]) + "\n"


def first_reasons(record):
    """Why a record did not pass before the integration."""
    if record.mosaic:
        return ["mosaic"]
    info = info_of(record.fields[7])
    if "MERGE" not in info:
        return ["module_only"]
    reasons = [info["MERGE"]] if info["MERGE"] in UNSURE else []
    if "," not in info["ERROR_MODES"]:
        reasons.append("one_error_mode")
    # A copy-number variant can have two kinds of evidence, and still not pass because of a conflict about the structural variant that is the same event.
    return reasons or ["conflict"]


def without_phase(info, keys, values):
    """The information and the values without a phase, which needs two copies."""
    sample = dict(zip(keys.split(":")[1:], values.split(":")))
    if sample.get("PS", ".") == ".":
        return info, values
    fields = info_of(info)
    fields.pop("PHASE_VOTES", None)
    return info_text(fields | {"UNPHASED": "copies"}), ":".join((sample | {"PS": "."}).values())


def write_callset(options, genome, tiers, added):
    known = {line.partition(",")[0] for line in genome.header}
    more = [line for line in genome.mosaic_header[:-1] if line.startswith(("##INFO", "##FORMAT", "##FILTER", "##ALT")) and line.partition(",")[0] not in known]
    own = {f"##INFO=<ID={name}": f'##INFO=<ID={name},Number={number},Type={kind},Description="{text}">\n' for name, (number, kind, text) in options["info"].items()}
    kept = [line for line in [*genome.header[:-1], *more] if line.partition(",")[0] not in own]
    written = 0
    with compressed("integrated.vcf.gz") as output:
        output.writelines([*kept, *own.values(), *tiers.rules.header(), genome.header[-1]])
        for record in genome.records(added):
            output.write(tiers.judge(record))
            written += 1
    if written != sum(genome.counts.values()) or written != sum(tiers.counts["tiers"].values()):
        raise Refused("The numbers do not add up: the integrated callset has another number of records than its parts")


# --- What nobody could judge ---


class Union:
    """Places without overlap, for the question how much of a stretch they cover."""

    def __init__(self, places):
        self.starts, self.ends, self.before = [], [], [0]
        for start, end in sorted(places):
            if self.ends and start <= self.ends[-1]:
                if end > self.ends[-1]:
                    self.before[-1] += end - self.ends[-1]
                    self.ends[-1] = end
            else:
                self.starts.append(start)
                self.ends.append(end)
                self.before.append(self.before[-1] + end - start)

    def up_to(self, position):
        number = bisect_right(self.starts, position)
        return self.before[number] - max(self.ends[number - 1] - position, 0) if number else 0

    def covered(self, start, end):
        return self.up_to(end) - self.up_to(start)

    def rest(self, length):
        """What is not covered, up to the end of the contig."""
        for start, end in zip([0, *self.ends], [*self.starts, length]):
            if start < end:
                yield start, end


def write_places(options, genome, modules, survey):
    """Write the places without an answer, those that are callable, and the table of the genes."""
    texts = options["reasons"]
    exons = read_exons("genes.gff3.gz")
    genes = read_genes("phase_genes.tsv")
    blocks = read_blocks("blocks.bed")
    depth = Depth(read_document("cnvs.json"))
    uncovered = Uncovered()
    conflicts = defaultdict(list)
    for (contig, _, question), (start, end, reason, callers) in survey.conflicts.items():
        conflicts[contig].append(Gap(start, end, question, reason, "+".join(callers), texts[reason]))
    with compressed("unanswered.bed.gz") as output, compressed("callable.bed.gz") as callable_places, open("genes.tsv", "w") as table:
        output.write("#" + "\t".join(options["unanswered_columns"]) + "\n")
        table.write("\t".join(options["gene_columns"]) + "\n")
        for contig, length in genome.lengths.items():
            gaps = [*conflicts[contig]]
            gaps += module_gaps(contig, modules)
            gaps += uncovered.gaps(contig, length, modules, texts)
            gaps += depth.gaps(contig, length, texts)
            gaps += phase_gaps(contig, genome, blocks.get(contig, []), texts)
            gaps = [gap for gap in gaps if gap.end > gap.start]
            gaps = replace_missing_copies(contig, genome, gaps, texts)
            gaps.sort()
            output.writelines("\t".join(map(str, (contig, *gap))) + "\n" for gap in gaps)
            small = Union((gap.start, gap.end) for gap in gaps if gap.question == "small")
            callable_places.writelines(f"{contig}\t{start}\t{end}\n" for start, end in small.rest(length))
            write_genes(table, options, contig, genes.pop(contig, []), exons, gaps, genome, modules)
    uncovered.close()
    if genes:
        raise Refused("The table of the phase has a gene on a contig that the callset does not name")


class Uncovered:
    """The places that cover.py found, contig by contig."""

    def __init__(self):
        self.process = decompressed("uncovered.tsv.gz", text=True)
        self.contigs = groupby((line.rstrip("\n").split("\t") for line in self.process.__enter__()), key=lambda fields: fields[0])
        self.next = next(self.contigs, None)

    def gaps(self, contig, length, modules, texts):
        if self.next is None or self.next[0] != contig:
            # DeepVariant did not look at this contig. A module can have done so.
            for question, reason in (("small", "no_caller"), ("structural", "not_measured")):
                answered = Union((start, end) for start, end, locus in modules.regions.get(contig, ()) if question in locus.document["decides"] and locus.document["state"] != "not_assessed")
                yield from (Gap(start, end, question, reason, "deepvariant", texts[reason]) for start, end in answered.rest(length))
            return
        for _, start, end, reason in self.next[1]:
            if reason != "called":
                yield Gap(int(start), int(end), "small", reason, "deepvariant", texts[reason])
                if reason in ("no_usable_reads", "no_sequence"):
                    yield Gap(int(start), int(end), "structural", reason, "deepvariant", texts[reason])
        self.next = next(self.contigs, None)

    def close(self):
        if self.next is not None:
            raise Refused("The gVCF file of DeepVariant has a contig that the callset does not name, or another order of the contigs")
        self.process.__exit__(None, None, None)


class Depth:
    """What the callers of copy-number variants did not judge."""

    def __init__(self, callset):
        self.regions = defaultdict(list)
        for region in callset["regions"]:
            self.regions[region["chromosome"]].append(region)
        self.not_run = [f"{entry['caller']}: {entry['reason']}" for entry in callset["not_assessed"]]

    def gaps(self, contig, length, texts):
        regions = self.regions[contig]
        for start, end in Union((region["start"], region["end"]) for region in regions if region["reason"] is None).rest(length):
            said = [f"{region['caller']}: {region['reason']}" for region in regions if region["reason"] and region["start"] < end and start < region["end"]]
            yield Gap(start, end, "copy_number", "not_judged", "read_depth", " ".join(dict.fromkeys([f"{texts['not_judged']}.", *said, *self.not_run])))


def module_gaps(contig, modules):
    for locus in modules.loci:
        part = locus.document
        if part["state"] == "not_assessed":
            reason = "never_assessed" if part["not_assessed"]["cause"] == "always" else "module_not_assessed"
            for region in part["regions"]:
                if region["chromosome"] == contig:
                    for question in part["decides"] or [locus.module]:
                        yield Gap(region["start"], region["end"], question, reason, locus.name, part["not_assessed"]["reason"])


def phase_gaps(contig, genome, blocks, texts):
    for start, end, copies in genome.parts(contig):
        if copies is None:
            yield Gap(start, end, "copies", "copies_unclear", "karyotype", texts["copies_unclear"])
        if copies != 2:
            yield Gap(start, end, "phase", "not_two_copies", "karyotype", texts["not_two_copies"])
            continue
        for first, last in Union(blocks).rest(genome.lengths[contig]):
            if first < end and start < last:
                yield Gap(max(first, start), min(last, end), "phase", "no_block", "longphase", texts["no_block"])


def replace_missing_copies(contig, genome, gaps, texts):
    """A chromosome that the sample does not have needs no other reason."""
    for start, end, copies in genome.parts(contig):
        if copies == 0:
            gaps = [gap for gap in gaps if gap.question not in EVERYTHING or not (start <= gap.start and gap.end <= end)]
            gaps += [Gap(start, end, question, "no_copy", "karyotype", texts["no_copy"]) for question in EVERYTHING]
    return gaps


def read_blocks(path):
    blocks = {}
    for line in Path(path).read_text().splitlines():
        if not line.startswith("#"):
            contig, start, end = line.split("\t")[:3]
            blocks.setdefault(contig, []).append((int(start), int(end)))
    return blocks


def read_genes(path):
    """The rows of the table of the phase, by contig."""
    genes = {}
    names, *rows = Path(path).read_text().splitlines()
    for row in rows:
        gene = dict(zip(names.split("\t"), row.split("\t"), strict=True))
        genes.setdefault(gene["contig"], []).append(gene)
    return genes


def read_exons(path):
    """The exons of each gene, in all of its transcripts together, by contig and gene."""
    exons = defaultdict(list)
    with gzip.open(path, "rt") as lines:
        for line in lines:
            if not line.startswith("#"):
                contig, _, feature, start, end, _, _, _, attributes = line.rstrip("\n").split("\t")
                if feature == "exon":
                    exons[contig, re.search("(?:^|;)gene_id=([^;]+)", attributes)[1]].append((int(start) - 1, int(end)))
    return exons


def write_genes(table, options, contig, genes, exons, gaps, genome, modules):
    unions = {question: {None: Union((gap.start, gap.end) for gap in gaps if gap.question == question)} for question in EVERYTHING}
    for question, reasons in unions.items():
        for reason in {gap.reason for gap in gaps if gap.question == question}:
            reasons[reason] = Union((gap.start, gap.end) for gap in gaps if gap.question == question and gap.reason == reason)
    parts = genome.parts(contig)
    for gene in genes:
        start, end = int(gene["start"]), int(gene["end"])
        copies = {number for first, last, number in parts if first < end and start < last}
        copies = copies.pop() if len(copies) == 1 else None
        row = {name: gene[name] for name in ("contig", "start", "end", "gene_id", "gene_name", "gene_type")}
        row |= {"copies": "unclear" if copies is None else copies}
        for question, found in unions.items():
            share = 1 - found[None].covered(start, end) / (end - start)
            row[question] = {1: "yes", 0: "no"}.get(share, "partly")
            row[f"{question}_share"] = rounded(share)
            row[f"{question}_reasons"] = ",".join(sorted(reason for reason, places in found.items() if reason and places.covered(start, end))) or "."
        coding = Union(exons.get((contig, gene["gene_id"]), ()))
        bases = coding.before[-1]
        missing = sum(unions["small"][None].covered(first, last) for first, last in zip(coding.starts, coding.ends))
        row["small_exon_share"] = rounded(1 - missing / bases) if bases else "."
        row |= {"phase": gene["state"] if copies == 2 else "not_two_copies", "phase_weakest_link": gene["weakest_link"] if copies == 2 else ".", "phase_no_genotype": gene["no_genotype"]}
        row["modules"] = ",".join(f"{locus.name}/{locus.document['state']}" for locus in modules.loci if concerns(locus.document, gene, contig, start, end)) or "."
        table.write("\t".join(str(row[name]) for name in options["gene_columns"]) + "\n")


def rounded(share):
    """A share that is almost 1 must not look like a complete answer, and one that is almost 0 not like none."""
    return f"{min(max(share, 0.0001), 0.9999) if 0 < share < 1 else share:.4f}".rstrip("0").rstrip(".")


def concerns(locus, gene, contig, start, end):
    """Whether a module names the gene, or decides about a part of it."""
    return gene["gene_name"] in locus["genes"] or locus["decides"] and any(
        region["chromosome"] == contig and region["start"] < end and start < region["end"] for region in locus["regions"])


# --- Numbers ---


def write_metrics(genome, tiers):
    write_document("metrics.json", {"schema_version": 1, "records": dict(genome.counts), **{name: dict(count) for name, count in tiers.counts.items()}})
    htslib = subprocess.run(["bgzip", "--version"], check=True, text=True, capture_output=True).stdout.splitlines()[0].split()[-1]
    write_document("versions.json", {"python": platform.python_version(), "htslib": htslib})


def write_document(path, document):
    Path(path).write_text(json.dumps(document, indent=2, allow_nan=False) + "\n")


run(main)
