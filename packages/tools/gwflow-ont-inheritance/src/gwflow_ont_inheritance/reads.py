"""Count the reads of a person that show a variant, those that are like the reference, and those that show neither."""

from bisect import bisect_left, bisect_right
from collections import Counter

import edlib
import pysam

FLANK = 20  # Bases on each side of a small variant. A read must go across all of them.
GAP = 20_000  # A longer stretch without a place to look at is skipped in the alignment.
LONGEST_WINDOW = 20_000  # Few reads go across more.
LONGEST_INLINE = 2000  # minimap2 can align a short inversion without a break, and a longer one never.
SHOWS, REFERENCE, AT_ONE_END, OTHER = range(4)  # What a read says. AT_ONE_END is also like the reference.
# The chance that a read which goes across one end is like the reference, if the variant is on one of two copies. The normal copy has both ends, and so has each side of a duplication.
NOT_SEEN = {"DEL": 2 / 3, "DUP": 4 / 5}
LEFT_OUT = pysam.FUNMAP | pysam.FSECONDARY | pysam.FQCFAIL | pysam.FDUP


class Alignment:
    """One alignment of a read, and the place in the read for a place in the reference."""

    def __init__(self, read):
        self.read, self.start, self.end = read, read.reference_start, read.reference_end
        self.references, self.lengths, self.queries = [], [], []
        reference, query = self.start, 0
        for operation, length in read.cigartuples:
            if operation in (0, 7, 8):
                self.references.append(reference)
                self.lengths.append(length)
                self.queries.append(query)
            if operation in (0, 2, 3, 7, 8):
                reference += length
            if operation in (0, 1, 4, 7, 8):
                query += length
        self.found_junctions = None

    def covers(self, start, end):
        return self.start <= start and end <= self.end

    def query(self, place):
        number = bisect_right(self.references, place) - 1
        return self.queries[number] + min(place - self.references[number], self.lengths[number])

    def bases(self, start, end):
        return self.read.query_sequence[self.query(start):self.query(end)]

    def net(self, start, end):
        """How many bases more than the reference the read has between two places."""
        return self.query(end) - self.query(start) - (end - start)

    @property
    def junctions(self):
        """The places that a read joins, if it is aligned in several parts: both ends, and the bases that the read has more than the reference between them."""
        if self.found_junctions is None:
            self.found_junctions = [*junctions(self.read)] if self.read.has_tag("SA") else []
        return self.found_junctions


def junctions(read):
    strand = "-" if read.is_reverse else "+"
    parts = [part(read.reference_name, read.reference_start, strand, read.cigartuples)]
    for text in read.get_tag("SA").strip(";").split(";"):
        contig, position, strand, cigar, quality, _ = text.split(",")
        parts.append(part(contig, int(position) - 1, strand, cigar_of(cigar)))
    parts.sort()
    for (_, query, contig, start, end, strand), (next_query, _, next_contig, next_start, next_end, next_strand) in zip(parts, parts[1:]):
        # The first part ends here in the direction of the read, and the second one starts there. `before` means that the sequence is to the left of the place.
        ends = [(contig, end, "before") if strand == "+" else (contig, start, "after"), (next_contig, next_start, "after") if next_strand == "+" else (next_contig, next_end, "before")]
        yield *sorted(ends, key=lambda end: (end[0], end[1])), next_query - query


def part(contig, start, strand, cigar):
    """Where one part of a read is: its start and end in the read as it was sequenced, and in the reference."""
    first, last = (cigar[index][1] if cigar[index][0] in (4, 5) else 0 for index in (0, -1))
    aligned = sum(length for operation, length in cigar if operation in (0, 1, 7, 8))
    begin = first if strand == "+" else last
    return begin, begin + aligned, contig, start, start + sum(length for operation, length in cigar if operation in (0, 2, 3, 7, 8)), strand


def cigar_of(text):
    return [("MIDNSHP=X".index(operation), int(length)) for length, operation in re.findall("([0-9]+)([MIDNSHP=X])", text)]


class Site:
    """A variant at which the reads of a person are counted."""

    type = None

    def __init__(self):
        self.haplotypes = Counter()  # The phase block and the haplotype of the reads that show it

    @property
    def counts(self):
        """The reads that show the variant, those that are like the reference, and the others."""
        numbers = self.numbers
        return numbers[SHOWS], numbers[REFERENCE] + numbers[AT_ONE_END], numbers[OTHER]

    @property
    def missed(self):
        """The chance that a person has the variant on one of two copies, and that all of the reads like the reference still look so."""
        numbers = self.numbers
        return 0.5 ** numbers[REFERENCE] * NOT_SEEN.get(self.type, 0.5) ** numbers[AT_ONE_END]

    def note(self, read):
        if read.has_tag("HP") and read.has_tag("PS"):
            self.haplotypes[str(read.get_tag("PS")), read.get_tag("HP")] += 1


class ShortSite(Site):
    """A small variant. A read shows what it is most like: the variant, the reference, or, in a repeat, a length that is neither."""

    def __init__(self, record, sequence):
        super().__init__()
        last = reach(record, sequence)
        self.start, self.end = max(record.start - FLANK, 0), min(last + FLANK, len(sequence))
        before, after = sequence[self.start:record.start], sequence[record.end:self.end]
        self.alleles = [before + record.inserted + after, sequence[self.start:self.end]]
        self.numbers = Counter()
        if not (record.deleted and record.inserted):
            change, rest = record.deleted or record.inserted, sequence[record.start:self.end]
            twice = rest.removeprefix(2 * change) if record.deleted else 2 * change + rest
            opposite = change + rest if record.deleted else rest.removeprefix(change)
            self.alleles += [before + other for other in (twice, opposite) if other != rest]
        self.points = [(self.start, self.end)]

    def judge(self, alignment):
        if alignment.read.is_supplementary or not alignment.covers(self.start, self.end):
            return None
        return most_like(alignment.bases(self.start, self.end), self.alleles)

    def add(self, read, says):
        self.numbers[says] += 1
        if says == SHOWS:
            self.note(read)


def most_like(bases, alleles):
    """Which allele the bases are most like. If two are equally close, nobody can say."""
    if bases == alleles[SHOWS]:
        return SHOWS
    if bases == alleles[REFERENCE]:
        return REFERENCE
    distances = [edlib.align(bases, allele, mode="NW", task="distance")["editDistance"] for allele in alleles] if bases else [0, 0]
    closest = min(distances)
    most = distances.index(closest)
    return most if distances.count(closest) == 1 and most in (SHOWS, REFERENCE) else OTHER


class LongSite(Site):
    """A structural variant. A read shows it if its length differs by about as much between both ends, or if it joins the same two places.

    A read is like the reference if it goes across the whole place, or across one end, without a change.
    """

    def __init__(self, record, sequence, similar):
        super().__init__()
        self.reads = {}
        self.type, self.contig, self.start, self.end, self.length, self.similar = record.type, record.contig, record.start, record.end, record.length, similar
        distance = similar.distance
        repeat = similar.repeats.around(record.start, record.end)
        start, end = repeat or (record.start, record.end)
        start, end = max(min(start, record.start) - distance, 0), min(max(end, record.end) + distance, len(sequence))
        self.whole = (start, end) if self.type != "BND" and end - start <= LONGEST_WINDOW else None
        # Inside of a repeat, the aligner can put the change anywhere, so one end alone says nothing.
        ends = {"BND": [self.start], "INS": []}.get(self.type, [self.start, self.end]) if not repeat or self.type == "BND" else []
        self.ends = [(max(place - distance, 0), min(place + distance, len(sequence))) for place in ends]
        self.points = [*self.ends, *([self.whole] if self.whole else [])]
        self.alleles = None
        if self.type == "INV" and self.whole and self.length <= LONGEST_INLINE:
            turned = sequence[self.start:self.end][::-1].translate(str.maketrans("ACGT", "TGCA"))
            self.alleles = [sequence[start:self.start] + turned + sequence[self.end:end], sequence[start:end]]
        self.joined = self.expected(record)

    def add(self, read, says):
        """Of a read with several alignments, the one that says most counts."""
        if says < self.reads.get(read.query_name, OTHER + 1):
            self.reads[read.query_name] = says
            if says == SHOWS:
                self.note(read)

    @property
    def numbers(self):
        return Counter(self.reads.values())

    def expected(self, record):
        """The pairs of places that the variant joins."""
        start, end = (self.contig, self.start), (self.contig, self.end)
        if self.type == "BND":
            side, contig, position, other = record.mate
            return [sorted([(*start, side), (contig, position, other)], key=lambda end: end[:2])]
        return {"DEL": [[(*start, "before"), (*end, "after")]], "DUP": [[(*start, "after"), (*end, "before")]],
                "INV": [[(*start, side), (*end, side)] for side in ("before", "after")]}.get(self.type, [])

    def judge(self, alignment):
        if any(self.fits(*junction) for junction in alignment.junctions):
            return SHOWS
        if self.whole and alignment.covers(*self.whole):
            if self.alleles:
                return most_like(alignment.bases(*self.whole), self.alleles)
            if self.type == "INV":
                return REFERENCE
            net = alignment.net(*self.whole) * (-1 if self.type == "DEL" else 1)
            if self.similar.lengths(max(net, 0), self.length):
                return SHOWS
            return REFERENCE if abs(net) <= (1 - self.similar.similarity) * self.length else OTHER
        across = [end for end in self.ends if alignment.covers(*end)]
        if any(abs(alignment.net(*end)) < SHORT for end in across):
            return AT_ONE_END
        return OTHER if across else None

    def fits(self, first, second, more):
        """Whether a read joins the places of this variant. `more` is the number of bases that the read has between them."""
        near = self.similar.distance
        for start, end in self.joined:
            if (first[0], first[2], second[0], second[2]) == (start[0], start[2], end[0], end[2]) and abs(first[1] - start[1]) <= near and abs(second[1] - end[1]) <= near:
                return self.type == "BND" or self.similar.lengths(second[1] - first[1], self.length)
        # A long insertion interrupts the read. It continues at the same place, or before it if the inserted bases are a copy of those beside it.
        if self.type != "INS" or first[0] != second[0] or first[2] == second[2]:
            return False
        between = second[1] - first[1]
        gained = more - between if first[2] == "before" else more + between
        return first[0] == self.contig and min(abs(first[1] - self.start), abs(second[1] - self.start)) <= near and self.similar.lengths(max(gained, 0), self.length)


def count(person, contig, sites, min_quality):
    """Look at all sites in one pass over the alignment of a person."""
    points = sorted(((start, end, number) for number, site in enumerate(sites) for start, end in site.points))
    if not points:
        return
    with pysam.AlignmentFile(f"{person}/alignment.bam", index_filename=f"{person}/alignment.bam.bai") as file:
        cluster, reach_of_cluster = [], 0
        for point in points:
            if cluster and point[0] > reach_of_cluster + GAP:
                look(file, contig, cluster, sites, min_quality)
                cluster, reach_of_cluster = [], 0
            cluster.append(point)
            reach_of_cluster = max(reach_of_cluster, point[1])
        look(file, contig, cluster, sites, min_quality)


def look(file, contig, points, sites, min_quality):
    starts, longest = [point[0] for point in points], max(end - start for start, end, _ in points)
    for read in file.fetch(contig, starts[0], max(point[1] for point in points)):
        if read.flag & LEFT_OUT or read.mapping_quality < min_quality:
            continue
        alignment = None
        seen = set()
        for number in range(bisect_left(starts, read.reference_start - longest), bisect_left(starts, read.reference_end)):
            _, end, site = points[number]
            if end > read.reference_start and site not in seen:
                seen.add(site)
                alignment = alignment or Alignment(read)
                says = sites[site].judge(alignment)
                if says is not None:
                    sites[site].add(read, says)
