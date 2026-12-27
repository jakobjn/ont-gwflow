"""The variants of one person on one contig, and when two of them are the same."""

from bisect import bisect_left, bisect_right
from itertools import combinations
from sys import intern

SHORT = 50  # Structural variants start at this length.
NEAR = 50  # Callers write the same sequence in different ways only within a few bases. Repeats are longer, but normalizing solves them.
MOST_NEAR, MOST_COMBINED = 6, 3  # A person seldom has more variants so close to each other. All combinations of them are tried.
BASES = {*"ACGTN"}


class Record:
    """A line of a callset. `start`, `deleted`, and `inserted` are its shortest and leftmost form, from 0. A symbolic allele has neither bases."""

    __slots__ = ("contig", "position", "id", "reference", "alternative", "filter", "kind", "zygosity", "copies", "side", "block", "share", "why", "duplicated", "copied",
                 "type", "start", "end", "length", "deleted", "inserted", "mate")

    def __init__(self, fields, sequence):
        info = info_of(fields[7])
        self.contig, self.id, self.reference, self.alternative, self.filter = intern(fields[0]), fields[2], fields[3], fields[4], intern(fields[6])
        self.position = int(fields[1])
        self.zygosity, self.copies = intern(info["ZYGOSITY"]), intern(info["EXPECTED_COPIES"])
        self.share, self.why, self.duplicated = info.get("SHARE"), intern(info.get("WHY_CHECK", ".")), "IN_DUPLICATION" in info
        self.kind = intern(info["CLASS"])
        if self.kind == "small":
            self.kind = "snv" if len(self.reference) == len(self.alternative) == 1 else "indel"
        genotype = value_of(fields, "GT")
        self.side = genotype.index("1") // 2 if genotype in ("0|1", "1|0") else None
        self.block = intern(value_of(fields, "PS")) if self.side is not None else None
        if self.block == ".":
            self.side = self.block = None
        self.place(info, sequence)

    def place(self, info, sequence):
        self.type, self.mate, self.copied = info.get("SVTYPE"), None, None
        if "DUPLICATED" in info:  # An insertion that is a second copy of these bases
            first, last = map(int, info["DUPLICATED"].split(","))
            self.copied = first - 1, last
        self.start = self.position - 1
        self.deleted = self.inserted = None
        if self.reference == "N" or not {*self.reference.upper(), *self.alternative.upper()} <= BASES:
            self.start = self.position  # The base before a symbolic allele does not belong to it.
            self.end = int(info.get("END", self.position))
            self.length = abs(int(info.get("SVLEN", self.end - self.start)))
            if self.type == "BND":
                self.mate = breakend(self.position, self.alternative)
            return
        self.start, self.deleted, self.inserted = shortest(self.start, self.reference.upper(), self.alternative.upper(), sequence)
        self.end = self.start + len(self.deleted)
        self.length = abs(len(self.inserted) - len(self.deleted))
        if self.type is None and self.length:
            self.type = "INS" if len(self.inserted) > len(self.deleted) else "DEL"

    @property
    def key(self):
        return (self.start, self.deleted, self.inserted) if self.deleted is not None else (self.start, self.end, self.alternative)

    @property
    def is_small(self):
        return self.kind in ("snv", "indel")

    @property
    def passes(self):
        return self.filter == "PASS"

    @property
    def tier(self):
        return "mosaic" if self.filter.startswith("MOSAIC") else self.filter


def breakend(position, alternative):
    """The two ends that are joined, each with the side of the position whose sequence is there: `before` or `after`."""
    mark = "[" if "[" in alternative else "]"
    contig, _, other = alternative.split(mark)[1].rpartition(":")
    return "after" if alternative[0] in "[]" else "before", contig, int(other), "after" if mark == "[" else "before"


def shortest(start, deleted, inserted, sequence):
    """The same change without the bases that both alleles have, as far to the left as possible."""
    while deleted and inserted and deleted[-1] == inserted[-1]:
        deleted, inserted = deleted[:-1], inserted[:-1]
    while deleted and inserted and deleted[0] == inserted[0]:
        start, deleted, inserted = start + 1, deleted[1:], inserted[1:]
    if deleted and inserted or not deleted + inserted:
        return start, deleted, inserted
    change, moved = deleted or inserted, 0
    while moved < start and sequence[start - moved - 1] == change[-1 - moved % len(change)]:
        moved += 1
    turned = len(change) - moved % len(change)
    change = change[turned:] + change[:turned]
    return (start - moved, change, "") if deleted else (start - moved, "", change)


def reach(record, sequence):
    """The last place at which an insertion or a deletion of bases gives the same sequence."""
    end, change = record.end, record.deleted or record.inserted
    if record.deleted and record.inserted:
        return end
    moved = 0
    while end + moved < len(sequence) and sequence[end + moved] == change[moved % len(change)]:
        moved += 1
    return end + moved


def longest_run(sequence, start, end):
    """The longest run of one base that touches this place."""
    longest, place = 0, max(start - 1, 0)
    while place < min(end + 1, len(sequence)):
        first = last = place
        while first and sequence[first - 1] == sequence[place]:
            first -= 1
        while last < len(sequence) and sequence[last] == sequence[place]:
            last += 1
        longest, place = max(longest, last - first), last
    return longest


def with_changes(sequence, start, end, records):
    """The bases of this place with some variants, or None if they overlap."""
    parts, place = [], start
    for record in sorted(records, key=lambda record: (record.start, record.end)):
        if record.start < place:
            return None
        parts += sequence[place:record.start], record.inserted
        place = record.end
    return "".join([*parts, sequence[place:end]])


def on_one_copy(records):
    """Whether variants can be on the same copy, as far as the phase says."""
    return all(first.block is None or first.block != second.block or first.side == second.side for first, second in combinations(records, 2))


class Calls:
    """The records of one person on one contig, by their place."""

    def __init__(self, records):
        self.records = records
        self.by_key = {}
        for record in records:
            # A record that passes comes first if the same variant is there twice.
            self.by_key.setdefault(record.key, []).insert(0 if record.passes else 99, record)
        self.small = sorted((record for record in records if record.is_small and record.deleted is not None), key=lambda record: record.start)
        self.small_starts = [record.start for record in self.small]
        # A caller can measure 48 bases in one person, and 52 in the next.
        self.large = sorted((record for record in records if record.kind == "structural" or record.is_small and record.length * 10 >= SHORT * 7), key=lambda record: record.start)
        self.large_starts = [record.start for record in self.large]
        self.changes = [record for record in records if record.type in ("DEL", "DUP") and (record.kind == "copy_number" or record.kind == "structural")]
        self.deletions = [record for record in self.changes if record.type == "DEL"]

    def beside(self, record, other):
        """The small variants close to a variant that the other person does not have in this form, the closest first."""
        first, last = bisect_left(self.small_starts, record.start - NEAR), bisect_right(self.small_starts, record.end + NEAR)
        found = [near for near in self.small[first:last] if near is not record and near.key not in other.by_key]
        return sorted(found, key=lambda near: abs(near.start - record.start))[:MOST_NEAR]


def same_sequence(record, own, other, sequence):
    """The variants of the other person that make the same sequence as this one, alone or with others beside it."""
    theirs = other.beside(record, own)
    if not theirs or record.deleted is None:
        return []
    ours = own.beside(record, other)
    start = max(min(near.start for near in (record, *ours, *theirs)) - 1, 0)
    end = max(near.end for near in (record, *ours, *theirs)) + 1
    made = {}
    for number in range(1, MOST_COMBINED + 1):
        for chosen in combinations(theirs, number):
            if on_one_copy(chosen) and (bases := with_changes(sequence, start, end, chosen)):
                made.setdefault(bases, chosen)
    for number in range(MOST_COMBINED):
        for chosen in combinations(ours, number):
            if on_one_copy([record, *chosen]) and (bases := with_changes(sequence, start, end, [record, *chosen])) in made:
                return made[bases]
    return []


class Similar:
    """When two large variants count as the same."""

    def __init__(self, options, repeats):
        self.distance, self.similarity, self.overlap = options["max_distance"], options["min_similarity"], options["min_overlap"]
        self.repeats = repeats

    def lengths(self, first, second):
        return min(first, second) >= self.similarity * max(first, second)

    def structural(self, record, start, length, type, mate=None):
        """Whether a structural variant from another callset is at about the same place, and has about the same length."""
        if {type, record.type} == {"INS", "DUP"}:
            # Callers write one duplication in both ways, and the inserted copy can be anywhere along the bases that are there twice.
            behind = (start - record.start) * (1 if type == "INS" else -1)
            return -self.distance <= behind <= max(length, record.length) + self.distance and self.lengths(length, record.length)
        if type != record.type:
            return False
        if type == "BND":
            return mate[:2] == record.mate[:2] and mate[3] == record.mate[3] and abs(mate[2] - record.mate[2]) <= self.distance and abs(start - record.start) <= self.distance
        repeat = self.repeats.around(record.start, record.end)
        close = abs(start - record.start) <= self.distance or repeat is not None and repeat == self.repeats.around(start, start)
        return close and self.lengths(length, record.length)

    def of(self, record, other):
        """The structural variant of the other person that is most like this one."""
        first, last = self.repeats.around(record.start, record.end) or (record.start, record.start)
        if record.type == "INS":
            first = min(first, record.start - int(record.length / self.similarity))  # The start of a duplication
        elif record.type == "DUP":
            last = max(last, record.end)
        found = [near for near in other.large[bisect_left(other.large_starts, first - self.distance):bisect_right(other.large_starts, last + self.distance)]
                 if self.structural(record, near.start, near.length, near.type, near.mate)]
        return min(found, key=lambda near: (not near.passes, abs(near.length - record.length), abs(near.start - record.start)), default=None)

    def depth(self, record, other):
        """The deletion or duplication of the other person that overlaps most, whichever caller found it."""
        def shared(near):
            return (min(near.end, record.end) - max(near.start, record.start)) / max(near.length, record.length, 1)

        found = [near for near in other.changes if near.type == record.type and shared(near) >= self.overlap]
        return max(found, key=shared, default=None)
