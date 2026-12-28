"""What the parents say about each variant of the sample on one contig."""

import csv
from collections import defaultdict

ON_EVERY_COPY = "homozygous", "hemizygous", "homozygous_or_hemizygous"
HAS = "every_copy", "some_copies", "has"
CHILD = "child"
LEAST_VOTES = 2  # One other variant can have a wrong genotype.
LONGEST_MARGIN = 100_000


class Genome:
    """What the comparison needs of the reference."""

    def __init__(self, contig):
        with pysam.FastaFile("genome.fa") as file:
            self.sequence = file.fetch(contig).upper()
        self.repeats = Places(places_of("repeats.bed", contig))
        self.shared = Places(places_of("par.bed", contig)) if Path("par.bed").exists() else Places()


def places_of(path, contig):
    with open(path) as lines:
        return sorted((int(fields[1]), int(fields[2])) for fields in (line.split() for line in lines) if fields and fields[0] == contig)


def rows_of(path, contig):
    """The lines of a compressed file for one contig."""
    with subprocess.Popen(["tabix", path, contig], stdout=subprocess.PIPE, text=True) as process:
        yield from (line.rstrip("\n").split("\t") for line in process.stdout)
    if process.returncode:
        raise Refused("A compressed file cannot be read to its end")


class Person:
    """What was found in one person on one contig, and where nobody can say."""

    def __init__(self, role, contig, genome):
        self.role = role
        self.calls = Calls([Record(fields, genome.sequence) for fields in rows_of(f"{role}/calls.vcf.gz", contig)])
        self.callable = Places((int(fields[1]), int(fields[2])) for fields in rows_of(f"{role}/callable.bed.gz", contig))
        unanswered = defaultdict(list)
        for fields in rows_of(f"{role}/unanswered.bed.gz", contig):
            unanswered[fields[3]].append((int(fields[1]), int(fields[2])))
        self.unanswered = {question: Places(sorted(places)) for question, places in unanswered.items()}
        self.sites = {}  # The site by the ID of the variant of the child

    def cannot_say(self, question, start, end):
        """The share of a place at which nobody can say whether there is such a variant."""
        return self.unanswered[question].covered(start, end) / max(end - start, 1) if question in self.unanswered else 0


class Variant:
    """A variant of the child, and what each parent says about it."""

    __slots__ = "record", "answers", "notes", "numbers", "missed", "joint", "mother_share", "origin", "copy", "copy_by", "votes", "segment", "run", "repeat"

    def __init__(self, record):
        self.record = record
        self.answers, self.notes, self.numbers, self.missed, self.joint = {}, [], {}, {}, []
        self.mother_share = self.origin = self.copy = self.copy_by = self.votes = self.segment = self.run = None
        self.repeat = False

    def answer(self, role, answer, *notes):
        self.answers[role] = answer
        self.notes = [note for note in self.notes if not note.startswith(f"{role}/")] + [f"{role}/{note}" for note in notes]

    def having(self, roles):
        return [role for role in roles if self.answers[role] in HAS]


class Comparison:
    def __init__(self, options, contig):
        self.options, self.contig = options, contig
        self.genome = Genome(contig)
        self.similar = Similar(options, self.genome.repeats)
        self.child = Person(CHILD, contig, self.genome)
        self.parents = {role: Person(role, contig, self.genome) for role in options["compared"]}
        self.variants = [Variant(record) for record in self.child.calls.records]
        self.segments = [segment for segment in options["segments"] if segment["chromosome"] == contig]
        self.duplications = Places(sorted(widened(record) for record in self.child.calls.records if record.type == "DUP" or record.copied))

    def run(self):
        for variant in self.variants:
            self.ask_the_calls(variant)
        self.count_reads()
        joint = self.read_joint_calls()
        for variant in self.variants:
            self.ask_the_reads(variant)
            variant.origin = self.origin(variant)
            self.describe(variant)
        self.find_copies()
        return joint

    # Which parent gives a copy, and what the calls say

    def givers(self, record):
        """The parents who give a copy of this place to the child."""
        sexes = self.options["sexes"]
        if self.contig == "chrM":
            return ["mother"]
        if self.contig in ("chrX", "chrY") and not self.genome.shared.contain(record.start, record.end):
            if self.contig == "chrY":
                return ["father"]
            if sexes.count("X") == 1 and "Y" in sexes:
                return ["mother"]
        return [*PARENTS]

    def ask_the_calls(self, variant):
        record = variant.record
        givers = self.givers(record)
        for role in PARENTS:
            if role not in self.parents:
                variant.answer(role, "not_compared")
            elif role not in givers:
                variant.answer(role, "no_copy")
            else:
                self.ask(variant, role)
        having = variant.having(givers)
        parents = self.parents_to_count(record, [self.parents[role] for role in givers if role in self.parents], having)
        # Of an inherited variant without a phase, only the haplotype of the reads can say on which copy it is.
        needs_haplotype = record.zygosity == "heterozygous" and record.block is None and len(having) == len(self.parents)
        if self.can_count(record) and (parents or needs_haplotype):
            for person in (self.child, *parents):
                person.sites[record.id] = ShortSite(record, self.genome.sequence) if record.is_small else LongSite(record, self.genome.sequence, self.similar)

    def parents_to_count(self, record, parents, having):
        """The parents who could still have it although nobody called it. Structural variants need the reads always, because no list has the places where their callers looked."""
        if not record.is_small or not having:
            return parents
        if record.zygosity == "homozygous":  # The second copy needs an explanation too.
            return [parent for parent in parents if parent.role not in having]
        return []

    def can_count(self, record):
        if record.is_small:
            return record.deleted is not None
        return record.kind == "structural" and record.type in ("DEL", "INS", "DUP", "INV", "BND")

    def ask(self, variant, role):
        record, parent = variant.record, self.parents[role]
        found, note = self.find(record, parent)
        if found:
            variant.answer(role, on_copies(found), *([note] if note else []), *(["check"] if any(not near.passes for near in found) else []))
            if self.contig == "chrM":
                variant.mother_share = found[0].share
        elif record.kind == "copy_number":
            judged = 1 - parent.cannot_say("copy_number", record.start, record.end) >= self.options["min_overlap"]
            variant.answer(role, *(["absent"] if judged else ["not_known", "not_judged"]))
        elif record.is_small:
            called = parent.callable.contain(record.start, record.end)
            variant.answer(role, *(["absent"] if called else ["not_known", "not_callable"]))
        else:
            variant.answer(role, "not_known", "no_method")

    def find(self, record, parent):
        """The variants of a parent that are the same as this one, and a note if they look different."""
        if exact := parent.calls.by_key.get(record.key):
            if exact[0].type == record.type:
                return exact[:1], None
        if record.is_small:
            return same_sequence(record, self.child.calls, parent.calls, self.genome.sequence), "other_form"
        near = self.similar.depth(record, parent.calls) if record.kind == "copy_number" else self.similar.of(record, parent.calls)
        return [near] if near else [], "similar"

    # What the reads and the joint call say

    def count_reads(self):
        for person in (self.child, *self.parents.values()):
            count(person.role, self.contig, [*person.sites.values()], self.options["min_mapping_quality"])

    def ask_the_reads(self, variant):
        record = variant.record
        if site := self.child.sites.get(record.id):
            variant.numbers[CHILD] = site.counts
        for role, parent in self.parents.items():
            if not (site := parent.sites.get(record.id)):
                continue
            shows, reference, _ = variant.numbers[role] = site.counts
            variant.missed[role] = site.missed
            joint = max((row["people"][role] for row in variant.joint), key=lambda numbers: numbers["with"], default={"with": 0})
            if variant.answers[role] in HAS:
                continue
            if joint["with"] > shows:
                variant.numbers[role] = joint["with"], joint["without"], 0
                variant.answer(role, "reads", "joint")
            elif shows:
                variant.answer(role, "reads")
            elif self.nobody_looked(record, parent):
                variant.answer(role, "not_known", "not_callable")
            else:
                variant.answer(role, *(["absent"] if reference else ["not_known", "no_reads"]))

    def nobody_looked(self, record, parent):
        if record.is_small:
            return not parent.callable.contain(record.start, record.end)
        return any(parent.cannot_say("structural", max(place - 1, 0), place + 1) for place in (record.start, record.end))

    def read_joint_calls(self):
        """The joint calls that the child has, each linked to its records of the same event."""
        if not self.options["joint"]:
            return []
        large = [variant for variant in self.variants if variant.record.kind == "structural"]
        found = []
        for fields in rows_of("joint.vcf.gz", self.contig):
            info = info_of(fields[7])
            keys = fields[8].split(":")
            people = {role: dict(zip(keys, value.split(":"))) for role, value in zip((CHILD, *self.options["compared"]), fields[9:], strict=True)}
            if "1" not in people[CHILD]["GT"]:
                continue
            start, length = int(fields[1]), abs(int(info.get("SVLEN", "0")))
            same = [variant for variant in large if self.similar.structural(variant.record, start, length, info["SVTYPE"])] if info["SVTYPE"] != "BND" else []
            row = {"id": fields[2], "contig": self.contig, "position": start, "end": info.get("END", "."), "type": info["SVTYPE"], "length": info.get("SVLEN", "."), "filter": fields[6],
                   "people": {role: {"genotype": values["GT"], "with": int(values["DV"]), "without": int(values["DR"])} for role, values in people.items()},
                   "records": [variant.record.id for variant in same]}
            for variant in same:
                variant.joint.append(row)
            found.append(row)
        return found

    # Where the variant is from

    def origin(self, variant):
        record, givers = variant.record, self.givers(variant.record)
        having = variant.having(givers)
        others = {role: variant.answers[role] for role in givers if role not in having}
        if not having:
            if "reads" in others.values():
                return "maybe_parent"
            return "new" if {*others.values()} == {"absent"} else "not_known"
        if len(givers) == 1:
            return givers[0]
        if record.zygosity == "homozygous":
            if not others:
                return "both"
            return "half_explained" if {*others.values()} <= {"absent", "reads"} else "inherited"
        if {*others.values()} == {"absent"}:
            return having[0]
        # A parent with the variant on every copy gave it. If the sample has it on one of two copies, the other parent did not.
        sure = [role for role in having if variant.answers[role] == "every_copy"]
        on_one_of_two = record.zygosity == "heterozygous" and record.copies == "2" and not self.is_doubled(record)
        return sure[0] if on_one_of_two and len(sure) == 1 else "inherited"

    def describe(self, variant):
        record = variant.record
        if variant.origin == "half_explained":
            other, = (role for role in PARENTS if variant.answers[role] not in HAS)
            if any(near.start <= record.start and record.end <= near.end for near in self.parents[other].calls.deletions):
                variant.notes.append(f"{other}/deletion")
        variant.repeat = bool(self.genome.repeats.covered(max(record.start - 1, 0), record.end + 1))
        if record.kind == "indel" and record.deleted is not None:
            variant.run = longest_run(self.genome.sequence, record.start, record.end)
        variant.segment = next((segment for segment in self.segments if segment["start"] <= record.start < segment["end"]), None)

    # On which copy of the child it is

    def find_copies(self):
        clear = [variant for variant in self.variants if self.has_clear_copies(variant)]
        for variant in clear:
            self.ask_the_genotypes(variant)
        self.make_votes(clear)
        for variant in clear:
            record = variant.record
            if variant.copy is None and record.zygosity in ("heterozygous", "unknown"):
                if record.type == "DEL" and record.length >= SHORT:
                    self.decide(variant, "inside", self.left_inside(record))
                if variant.copy is None:
                    self.ask_the_phase(variant)

    def has_clear_copies(self, variant):
        """Whether the same parent always means the same copy at this place."""
        record, segment = variant.record, variant.segment
        if self.contig == "chrM" or record.zygosity == "contradiction":
            return False
        if segment and (segment["kind"] == "one_parent" or record.zygosity == "heterozygous"):
            return False
        if self.is_doubled(record):
            return False
        if record.copies == "1":
            return True
        if self.contig in ("chrX", "chrY") and self.options["sexes"] not in ("XX", "XY"):
            return False
        return record.copies == "2"

    def is_doubled(self, record):
        """Whether a duplication, of any tier, has a part of the place, so that there can be more copies than expected. A duplication does not double itself."""
        if record.type == "DUP" or record.copied:
            return False
        return bool(record.duplicated or self.duplications.covered(max(record.start - 1, 0), record.end + 1))

    def ask_the_genotypes(self, variant):
        givers = self.givers(variant.record)
        if len(givers) == 1:
            variant.copy, variant.copy_by = givers[0], "karyotype"
        elif variant.origin in (*PARENTS, "both"):
            variant.copy, variant.copy_by = variant.origin, "genotypes"

    def parent_by_genotype(self, variant):
        """The parent whose copy has a variant that only one of two copies has. With one parent alone, a variant that this parent lacks is on the other copy, apart from a few new ones."""
        if variant.origin in PARENTS:
            return variant.origin
        if len(self.parents) == 1:
            role, = self.parents
            if variant.answers[role] == "absent":
                return other_of(role)
        return None

    def make_votes(self, clear):
        """The single-base variants whose copy the genotypes show, by their phase block: the position, and the parent who gave the first copy."""
        self.votes = defaultdict(list)
        for variant in clear:
            record = variant.record
            if record.kind == "snv" and record.passes and record.block and record.zygosity == "heterozygous" and record.copies == "2" and (parent := self.parent_by_genotype(variant)):
                self.votes[record.block].append((record.position, parent if record.side == 0 else other_of(parent)))

    def first_copy(self, block, record):
        """The votes of the closest variants on both sides for the parent who gave the first copy of a phase block."""
        votes, each_side = self.votes.get(block, []), self.options["votes_each_side"]
        before = bisect_left(votes, record.position, key=lambda vote: vote[0])
        after = bisect_right(votes, record.position, key=lambda vote: vote[0])
        return Counter(parent for _, parent in votes[max(before - each_side, 0):before] + votes[after:after + each_side])

    def ask_the_phase(self, variant):
        record, side = variant.record, variant.record.side
        block, by = record.block, "phase"
        if block is None:
            block, side, by = self.haplotype_of_reads(record)
        if block is not None:
            votes = self.first_copy(block, record)
            self.decide(variant, by, votes if side == 0 else Counter({other_of(parent): number for parent, number in votes.items()}))

    def haplotype_of_reads(self, record):
        """The phase block and the copy of the reads that show the variant, if they agree."""
        site = self.child.sites.get(record.id)
        blocks = Counter()
        for (block, _), number in (site.haplotypes if site else {}).items():
            blocks[block] += number
        for block, number in blocks.most_common(1):
            haplotype, most = max(((haplotype, site.haplotypes[block, haplotype]) for haplotype in (1, 2)), key=lambda found: found[1])
            if most >= LEAST_VOTES and most >= self.options["min_agreement"] * number:
                return block, haplotype - 1, "reads"
        return None, None, None

    def left_inside(self, deletion):
        """The votes for the copy that has the deletion. Inside of it, the sample shows only the copy of the other parent."""
        votes = Counter()
        first, last = (bisect_left(self.variants, place, key=lambda variant: variant.record.position) for place in (deletion.position, deletion.end + 1))
        inside = [variant for variant in self.variants[first:last] if variant.record.kind == "snv"]
        for variant in inside:
            if variant.record.passes and variant.record.zygosity in ON_EVERY_COPY and (parent := self.one_parent(variant)):
                votes[other_of(parent)] += 1
        own = {variant.record.start for variant in inside}
        for role, parent in self.parents.items():
            small = parent.calls.small
            for record in small[bisect_left(parent.calls.small_starts, deletion.start):bisect_left(parent.calls.small_starts, deletion.end)]:
                if record.kind == "snv" and record.passes and record.zygosity == "homozygous" and record.start not in own and self.child.callable.contain(record.start, record.end):
                    votes[role] += 1  # The sample lacks what every copy of this parent has.
        return votes

    def one_parent(self, variant):
        having = variant.having(PARENTS)
        absent = [role for role in PARENTS if variant.answers[role] == "absent"]
        if len(having) == len(absent) == 1:
            return having[0]
        return other_of(absent[0]) if len(self.parents) == len(absent) == 1 else None

    def decide(self, variant, by, votes):
        """Take what most votes say. The numbers go with it, so that a reader can judge it."""
        total = votes.total()
        if total < LEAST_VOTES:
            return
        parent, most = votes.most_common(1)[0]
        if most >= self.options["min_agreement"] * total:
            variant.copy, variant.copy_by, variant.votes = parent, by, (most, total - most)


def widened(duplication):
    """The place that a duplication can cover. The read depth finds its ends only roughly."""
    if duplication.copied:
        return duplication.copied
    margin = min(duplication.length, LONGEST_MARGIN) if duplication.kind == "copy_number" else 0
    return duplication.start - margin, duplication.end + margin


def other_of(parent):
    return PARENTS[1 - PARENTS.index(parent)]


def on_copies(records):
    """On how many copies a parent has a variant, or several that make the same sequence."""
    if all(record.zygosity == "homozygous" or record.zygosity == "hemizygous" and record.copies == "1" for record in records):
        return "every_copy"
    return "some_copies" if any(record.zygosity in ("heterozygous", "mosaic") for record in records) else "has"


# The files of one contig


def write(comparison, number):
    """Write the lines of a contig, and return what the overview needs."""
    options = comparison.options
    counts, rows = Counter(), []
    with open(f"origins.{number}.txt", "w") as lines:
        for variant in comparison.variants:
            if options["withheld"]:
                variant = hidden(variant.record)
            record = variant.record
            counts["small" if record.is_small else record.kind, record.tier, variant.origin] += 1
            lines.write("\t".join([record.contig, str(record.position), record.id, record.reference, record.alternative, ".", record.filter, info_text(variant)]) + "\n")
            if variant.origin in ("new", "maybe_parent"):
                rows.append(row_of(variant, options))
    return counts, rows


def hidden(record):
    """Nothing of the parents is in the result as long as the laboratory has not settled its question."""
    variant = Variant(record)
    variant.answers, variant.origin = dict.fromkeys(PARENTS, "not_compared"), "not_known"
    return variant


def info_text(variant):
    info = [f"ORIGIN={variant.origin}", f"MOTHER={variant.answers['mother']}", f"FATHER={variant.answers['father']}"]
    values = {
        "PARENT_NOTES": ",".join(variant.notes),
        **{f"{role.upper()}_READS": ",".join(map(str, variant.numbers.get(role, ()))) for role in (CHILD, *PARENTS)},
        "MOTHER_SHARE": variant.mother_share, "COPY": variant.copy, "COPY_BY": variant.copy_by, "COPY_VOTES": ",".join(map(str, variant.votes or ())), "RUN": variant.run,
        "JOINT": ",".join(row["id"] for row in variant.joint), "SEGMENT": variant.segment and variant.segment["id"]}
    return ";".join([*info, *(f"{name}={value}" for name, value in values.items() if value), *(["REPEAT"] if variant.repeat else [])])


def row_of(variant, options):
    """The line of new_variants.tsv, with what decides about its place in the file."""
    record = variant.record
    row = dict.fromkeys(options["new_columns"], ".") | {
        "id": record.id, "contig": record.contig, "position": record.position, "reference": record.reference, "alternative": record.alternative, "kind": record.kind, "tier": record.tier,
        "why_check": record.why, "zygosity": record.zygosity, "origin": variant.origin, **variant.answers, "parent_notes": ",".join(variant.notes) or ".",
        "run": variant.run or ".", "repeat": "yes" if variant.repeat or (variant.run or 0) >= options["long_run"] else "no",
        "copy": variant.copy or ".", "copy_by": variant.copy_by or ".", "copy_votes": ",".join(map(str, variant.votes or ())) or ".", "joint": ",".join(row["id"] for row in variant.joint) or "."}
    doubts = []
    for role, (shows, reference, other) in variant.numbers.items():
        row |= {f"{role}_reads_with": shows, f"{role}_reads_reference": reference, f"{role}_reads_other": other}
        if role == CHILD or variant.answers[role] in ("no_copy", "not_compared"):
            continue
        if not shows and reference:
            row[f"{role}_chance_missed"] = f"{variant.missed[role]:.2g}"
        doubts.append(shows / (shows + reference) if shows else variant.missed[role])
    return row, max(doubts, default=1)
