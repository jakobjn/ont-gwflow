"""Compare each record of the integrated callset with public collections of variants."""

import bisect
import contextlib
from typing import NamedTuple

READS = {"colorsdb_small_vcf": "long", "gnomad_small_vcf": "short", "colorsdb_sv_vcf": "long", "ont1000g_sv_vcf": "long", "gnomad_sv_vcf": "short"}
SMALL = "colorsdb_small_vcf", "gnomad_small_vcf"
LONG = "colorsdb_sv_vcf", "ont1000g_sv_vcf", "gnomad_sv_vcf"
CLINVAR = "clinvar_vcf"
WORDS = {"DEL": "deletion", "INS": "insertion", "DUP": "duplication", "INV": "inversion", "CNV": "region with a variable number of copies"}
# A duplication next to itself is an insertion of the same sequence, and each database has its own word for it.
GROUPS = {"DEL": "loss", "INS": "gain", "DUP": "gain", "INV": "inversion"}
NOT_USED = "The reference bundle does not have this database."
NOT_FOUND = "The database has no such variant. That is no proof that it is rare, because nobody says whether its makers could look at this place."
NO_COPY_NUMBERS = "The database has no variants from read depth, so it says nothing about most of them. It has no similar deletion or duplication either."
LIMITATIONS = [
    "A database says nothing about the places that its makers could not judge. So a variant that it does not have can still be frequent, above all in a sequence that the genome has several times.",
    "An insertion is compared by its place and its length, and not by its sequence.",
    "ClinVar is compared by the alleles alone. Its file has no variants that it describes only by their ends, so a longer variant can be in ClinVar and not here.",
]


def main(options):
    genome = Genome("integrated.vcf.gz")
    given = options["given"]
    places = places_of_callset()
    similar = {name: SimilarVariants(name, genome, places, options) for name in LONG if name in given}
    with contextlib.ExitStack() as stack, AnnotationResult("known_variants", options["version"], given, LIMITATIONS) as result:
        exact = {name: stack.enter_context(same_alleles(name, genome)) for name in (*SMALL, CLINVAR) if name in given}
        result.document["unless_stated"] = {
            "small": [usual_answer(name, given, "not_found", NOT_FOUND) for name in SMALL], "structural": [usual_answer(name, given, "not_found", NOT_FOUND) for name in LONG],
            "copy_number": [usual_answer(name, given, *(("not_found", NOT_FOUND) if name == "gnomad_sv_vcf" else ("not_judged", NO_COPY_NUMBERS))) for name in LONG]}
        for record in records("integrated.vcf.gz"):
            says = {}
            if record.kind == "small":
                frequencies = [exact[name].frequency(record) for name in SMALL if name in given]
            else:
                frequencies = [similar[name].frequency(record) for name in LONG if name in given]
            if frequencies := [entry for entry in frequencies if entry]:
                says["frequencies"] = frequencies
            if CLINVAR in given and (entries := exact[CLINVAR].classifications(record)):
                says["clinvar"] = entries
            if says:
                result.annotated(record, **says)
            else:
                result.nothing(record)
    result.write()
    versions = {"gwflow-ont-known-variants": options["version"], "python": sys.version.split()[0],
                "htslib": subprocess.run(["bgzip", "--version"], capture_output=True, text=True, check=True).stdout.split()[2]}
    Path("versions.json").write_text(json.dumps(versions, indent=2) + "\n")


def usual_answer(name, given, state, text):
    return frequency(name, state, text) if name in given else frequency(name, "not_used", NOT_USED)


def frequency(database, state, text, counts=None, match=None):
    count, number, unit, homozygous, hemizygous = counts or (None,) * 5
    return {"database": database, "reads": READS[database], "state": state, "count": count, "number": number, "unit": unit, "share": count / number if number else None,
            "homozygous": homozygous, "hemizygous": hemizygous, "match": match, "text": text}


def counted(database, state, text, counts, match):
    """What a record of a database says. Without the number of usable genotypes it says nothing."""
    if not counts[1]:
        return frequency(database, "not_judged", f"{text} The database does not say in how many people it looked.", match=match)
    return frequency(database, state, text, counts, match)


class Genome:
    """The contigs of the callset. A database can have other names for them."""

    def __init__(self, path):
        with decompressed(path) as lines:
            self.lengths = {name: int(length) for line in lines if line.startswith("##contig") for name, length in re.findall(r"ID=([^,>]+).*length=(\d+)", line)}
        self.order = {name: number for number, name in enumerate(self.lengths)}

    def own_name(self, contig):
        """Its name in the callset. None if the callset does not have it."""
        for name in (contig, "chrM" if contig in ("M", "MT") else f"chr{contig}"):
            if name in self.lengths:
                return name
        return None


def published_records(database, lines, genome):
    """The contig, the position, and the rest of each line, with the names of the callset."""
    names = {}
    for line in lines:
        if line.startswith("#"):
            for contig, length in re.findall(r"^##contig=<ID=([^,>]+).*length=(\d+)", line):
                if (own := genome.own_name(contig)) and genome.lengths[own] != int(length):
                    raise Refused(f"{database} is for another genome: {own} has another length")
            continue
        contig, position, rest = line.split("\t", 2)
        if contig not in names:
            names[contig] = genome.own_name(contig)
        if own := names[contig]:
            yield own, int(position), rest


def fields_of(info):
    return dict(item.partition("=")[::2] for item in info.rstrip("\n").split(";"))


def alleles_counted(database, info):
    """How many alleles have the variant, and of how many. Then the people with it on both copies, and on their only one."""
    number = {name: int(value) for name, value in info.items() if value.isdecimal()}
    if database == "gnomad_small_vcf":
        # Outside of the pseudoautosomal regions, a man has one copy of chrX and chrY.
        homozygous, hemizygous = number.get("nhomalt"), number.get("AC_XY") if "non_par" in info else 0
    elif database == "gnomad_sv_vcf":
        homozygous, hemizygous = number.get("N_HOMALT"), number.get("N_HEMIALT_XY", 0)
    else:
        # AC_Hom counts alleles, and nhomalt also has the people with a single copy.
        homozygous, hemizygous = number["AC_Hom"] // 2 if "AC_Hom" in number else None, number.get("AC_Hemi")
    return number.get("AC", 0), number.get("AN"), "alleles", homozygous, hemizygous


@contextlib.contextmanager
def same_alleles(database, genome):
    with decompressed(database, published=True) as lines:
        reader = SameAlleles(database, lines, genome)
        yield reader
        reader.finish()


class SameAlleles:
    """A database in the order of the genome, which is read next to the callset."""

    END = float("inf"), 0

    def __init__(self, database, lines, genome):
        self.database, self.order, self.rows = database, genome.order, published_records(database, lines, genome)
        self.contigs, self.place, self.asked, self.here = set(), (-1, 0), None, []
        self._read()
        if self.place == self.END:
            raise Refused(f"{database} has no records for this genome")

    def _read(self):
        before = self.place
        for contig, position, rest in self.rows:
            self.place, self.rest = (self.order[contig], position), rest
            self.contigs.add(contig)
            if self.place < before:
                raise Refused(f"{self.database} is not in the order of the genome")
            return
        self.place = self.END

    def finish(self):
        """Read the rest. A file in another order looks like one without some of its contigs until then."""
        while self.place != self.END:
            self._read()

    def _with_alleles(self, record):
        """The fields of each record with the same alleles, from its ID on."""
        place = self.order[record.contig], record.position
        if place != self.asked:
            while self.place < place:
                self._read()
            self.asked, self.here = place, []
            while self.place == place:
                self.here.append(self.rest.split("\t", 6)[:6])
                self._read()
        for name, ref, alt, _, tier, info in self.here:
            if "," in alt:
                raise Refused(f"{self.database} has a record with several alternative alleles")
            if (ref.upper(), alt.upper()) == (record.ref.upper(), record.alt.upper()):
                yield name, tier, fields_of(info)

    def frequency(self, record):
        for name, tier, info in self._with_alleles(record):
            state, text = "found", "The database has the same alleles at the same place."
            if tier not in ("PASS", "."):
                state, text = "doubtful", f"The database marks its record as unreliable: {tier}."
            match = {"id": None if name == "." else name, "rule": "same_alleles", "contig": record.contig, "position": record.position, "end": record.position + len(record.ref) - 1, "length": record.length, "others": 0}
            return counted(self.database, state, text, alleles_counted(self.database, info), match)
        if record.contig not in self.contigs:
            return frequency(self.database, "not_judged", f"The database has no variants on {record.contig}.")
        return None

    def classifications(self, record):
        if record.symbolic:
            return []
        return [{"id": name, "classification": info.get("CLNSIG", "no_classification_for_the_single_variant"), "conflicting": info.get("CLNSIGCONF"), "review": info.get("CLNREVSTAT", "not_stated"),
                 "conditions": [condition for condition in info.get("CLNDN", "").split("|") if condition], "rule": "same_alleles"} for name, _, info in self._with_alleles(record)]


class Place(NamedTuple):
    start: int
    end: int
    length: int
    type: str


def places_of_callset():
    """Where the structural variants of the callset are, by contig and in the order of their start. Those without a length cannot be compared."""
    places = {}
    for record in records("integrated.vcf.gz"):
        if record.kind != "small" and record.type in GROUPS and record.length:
            places.setdefault(record.contig, []).append((record.position, record.id, Place(record.position, record.end, record.length, record.type)))
    for contig in places.values():
        contig.sort()
    return places


class Best:
    """The most similar record so far, and how many there are. A reliable record comes before the others."""

    __slots__ = "rank", "entry", "number"

    def __init__(self):
        self.rank, self.entry, self.number = None, None, 0

    def add(self, rank, entry):
        self.number += 1
        if self.rank is None or rank < self.rank:
            self.rank, self.entry = rank, entry


class SimilarVariants:
    """What a database says about the structural variants of the callset. Those are few, so they stay in memory and the database does not, and it can have any order."""

    def __init__(self, database, genome, places, options):
        self.database, self.places, self.options, self.contigs, self.best = database, places, options, set(), {}
        with decompressed(database, published=True) as lines:
            for contig, position, rest in published_records(database, lines, genome):
                self.contigs.add(contig)
                if contig in self.places:
                    self._compare(contig, position, rest)
        if not self.contigs:
            raise Refused(f"{database} has no records for this genome")

    def _compare(self, contig, position, rest):
        name, ref, alt, _, tier, info = rest.split("\t", 6)[:6]
        info = fields_of(info)
        other = place_of(position, ref, alt, info)
        if not other:
            return
        places = self.places[contig]
        # No variant that starts further away than this can be similar.
        reach = self.options["max_distance"] + other.length / min(self.options["min_size_ratio"], self.options["min_overlap"])
        for number in range(bisect.bisect_left(places, (other.start - reach,)), len(places)):
            start, record_id, own = places[number]
            if start > other.end + reach:
                break
            if (difference := self._difference(own, other)) is not None:
                entry = self._entry(contig, own, other, None if name == "." else name, tier, info)
                rank = ("found", "doubtful", "not_judged").index(entry["state"]), difference
                self.best.setdefault(record_id, Best()).add(rank, entry)

    def _difference(self, own, other):
        """The bases by which they differ in their ends and their length. None if they are not similar."""
        overlap = min(own.end, other.end) - max(own.start, other.start)
        covers = own.end > own.start and other.end > other.start and overlap >= self.options["min_overlap"] * max(own.end - own.start, other.end - other.start)
        ends = abs(own.start - other.start) + abs(own.end - other.end)
        if other.type == "CNV":
            return ends if covers and own.type != "INV" else None
        if GROUPS[own.type] != GROUPS[other.type] or min(own.length, other.length) < self.options["min_size_ratio"] * max(own.length, other.length):
            return None
        lengths = abs(own.length - other.length)
        near = self.options["max_distance"]
        if {own.type, other.type} == {"INS", "DUP"}:
            # The inserted copy can be anywhere along the sequence that is there twice.
            outside = max(0, -overlap)
            return outside + lengths if outside <= near else None
        if covers or max(abs(own.start - other.start), abs(own.end - other.end)) <= near:
            return ends + lengths
        return None

    def _entry(self, contig, own, other, name, tier, info):
        match = {"id": name, "rule": "similar", "contig": contig, "position": other.start, "end": other.end, "length": other.length, "others": 0}
        text = f"A similar {WORDS[other.type]} of {other.length:,} bases at {contig}:{other.start:,}. It can be another variant."
        if other.type == "CNV":
            if contig in ("chrX", "chrY"):
                return frequency(self.database, "not_judged", f"{text} The database counts the copies of men and women together.", match=match)
            people = {int(copies): int(number) for copies, number in zip(info["CN_STATUS"].split(","), info["CN_COUNT"].split(","))}
            if GROUPS[own.type] == "loss":
                word, changed, without = "fewer", sum(number for copies, number in people.items() if copies < 2), people.get(0, 0)
            else:
                word, changed, without = "more", sum(number for copies, number in people.items() if copies > 2), None
            counts = changed, int(info["CN_NUMBER"]), "people", without, None
            text = f"{text} These people have {word} than two copies."
        else:
            counts = alleles_counted(self.database, info)
        if tier not in ("PASS", "."):
            return counted(self.database, "doubtful", f"{text} The database marks this record as unreliable: {tier}.", counts, match)
        return counted(self.database, "found", text, counts, match)

    def frequency(self, record):
        if record.type == "BND":
            return frequency(self.database, "not_judged", "A single end of a rearrangement cannot be compared with the database.")
        if best := self.best.get(record.id):
            best.entry["match"]["others"] = best.number - 1
            return best.entry
        if record.contig not in self.contigs:
            return frequency(self.database, "not_judged", f"The database has no variants on {record.contig}.")
        if not record.length:
            return frequency(self.database, "not_judged", "Nobody knows how long the variant is, so it cannot be compared with the database.")
        if record.type == "INV" and self.database == "ont1000g_sv_vcf":
            return frequency(self.database, "not_judged", "The database has no inversions.")
        return None


def place_of(position, ref, alt, info):
    """Where a structural variant of a database is. None for a type that cannot be compared, and without a length."""
    kind = info.get("SVTYPE")
    if kind is None:
        # This database has only sequences, and a complex change counts as a deletion or an insertion of its net length.
        kind = "INS" if len(alt) > len(ref) else "DEL"
    if kind not in WORDS:
        return None
    end = position if kind == "INS" else int(info.get("END", position + len(ref) - 1))
    if "SVLEN" in info:
        length = abs(int(info["SVLEN"]))  # gnomAD has -1 for an insertion of unknown length. No structural variant is similar to one base.
    else:
        length = end - position if alt.startswith("<") else abs(len(alt) - len(ref))
    return Place(position, end, length, kind) if length else None


run(main)
