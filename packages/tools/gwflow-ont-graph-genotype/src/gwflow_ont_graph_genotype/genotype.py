"""Ask the graph about the calls of one chromosome.

It reads graph.gbz of `split.py`, which holds this chromosome alone, and placed.gaf.gz with the alignments of `place.py`, and writes answers.tsv.
"""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from functools import cached_property
from itertools import takewhile

import edlib

MIN_MAPPING_QUALITY = 5  # The value that the vg documentation has for `vg pack`
SV_LENGTH = 50
# How far the share of reads with an allele can be from the one that is expected: with half of the copies by chance, and with none or all by mistakes
MIXED, STRAY = 0.2, 0.1
NEAR = 10  # An aligner can write a difference this many bases beside a call.
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def main(chromosome, cores, min_genotype_quality, min_reads, min_sequence_similarity, min_homopolymer_length):
    genome = pysam.FastaFile("genome.fa")
    alleles = chosen(chromosome, genome)
    with open("graph.gbz", "rb") as graph:
        first = graph.read(len(NO_GRAPH))
    if not alleles:
        answers = []
    elif not first:
        raise Refused("There are calls to examine, but the graph was not split")
    elif first == NO_GRAPH:
        answers = [Answer(name, "no_graph") for name in alleles]
    else:
        calls = {name: Call(name, allele, min_sequence_similarity) for name, allele in alleles.items()}
        read_alignments(calls, chromosome, min_homopolymer_length)
        one_copy = one_copy_regions(chromosome, genome.get_reference_length(chromosome))
        in_graph = [call for call in calls.values() if call.status == "in_graph"]
        if in_graph:
            call_variants(chromosome, one_copy, cores)
            read_variants(in_graph, chromosome, genome, min_genotype_quality)
        answers = []
        for call in calls.values():
            ploidy = 1 if any(start <= call.allele.low < end for start, end in one_copy) else 2
            answers.append(call.answer(ploidy, min_reads))
    write_table(f"answers.{chromosome}.tsv", Answer, answers)


class Call:
    """A call, its place in the graph, and what the reads and `vg call` say there."""

    def __init__(self, name, allele, min_similarity):
        self.name, self.allele = name, allele
        length = abs(len(allele.new) - len(allele.old)) or len(allele.new)
        # The callers and the graph can write one structural variant with a few other bases. A small variant is the same, or it is another one.
        self.tolerance = int((1 - min_similarity) * length) if length >= SV_LENGTH else 0
        self.status = "too_many_reads"  # The sequence of such a call was not aligned.
        # The nodes of the reference with bases before the call, and those with bases after it, with where they start and end on the reference
        self.left, self.right = {}, {}
        self.blurred = 0  # Reads whose path cannot be compared with the call, because another change reaches into its place
        self.having, self.others = [], []  # For each read with the allele, and for each other one, how it differs from its path in the graph
        self.copies, self.unsure = {}, False  # The best quality of each number of copies that `vg call` gives, and whether it doubts any

    def beside(self, node, start, end):
        """Take a node of the reference near the call, with its place on the reference."""
        if start < self.allele.low:
            self.left[node] = start
        if end > self.allele.high:
            self.right[node] = end

    def find(self, path):
        """Whether the graph has the call, by the path of the reference with the call in it."""
        self.status = "unclear"
        piece = path and path.quality >= MIN_MAPPING_QUALITY and path.piece(self)
        if piece and piece.bases is not None:
            self.status = "in_graph" if similar(piece.bases, self.allele.new, self.tolerance) else "not_in_graph"

    def count(self, read, min_homopolymer_length):
        piece = read.piece(self)
        if piece:
            self.blurred += piece.bases is None or self.nearly(piece.bases)
            group = self.having if similar(piece.bases, self.allele.new, self.tolerance) else self.others
            near = (edit for edit in read.edits if edit.position <= piece.end + NEAR and edit.position + edit.consumed >= piece.start - NEAR)
            group.append([edit._replace(position=edit.position - piece.start) for edit in near if not read.is_slip(edit, min_homopolymer_length)])

    def nearly(self, bases):
        """Whether an allele is another form of the same structural variant. It is not the call, but it says nothing against it either."""
        new, old = self.allele.new, self.allele.old
        return self.tolerance > 0 and abs(len(bases) - len(new)) < abs(len(bases) - len(old)) and not similar(bases, new, self.tolerance)

    def fits(self, reads):
        """Whether reads really have the alleles of their paths. A read with an allele that the graph lacks gets the path that is nearest to it.

        Such reads all differ from the path in the same way. They are those of a whole copy, so they are at least half of the reads with the
        allele, or of the others. Chance gives the same mistake to far fewer.
        """
        edits = sorted(((edit, number) for number, read in enumerate(reads) for edit in read), key=lambda item: item[0].order)
        needed, total, done = max(2, len(reads) / 4), 0, None
        for index, (edit, _) in enumerate(edits):
            if done and done.resembles(edit):
                continue
            alike = {number for _, number in takewhile(lambda item: edit.resembles(item[0]), edits[index:])}
            if len(alike) >= needed:
                total += edit.size
                done = edit
        return total <= self.tolerance

    def answer(self, ploidy, min_reads):
        having, reads = len(self.having), len(self.having) + len(self.others)
        share = having / reads if reads else 0
        copies = int(share * ploidy + 0.5)  # The nearest number of copies
        # `vg call` gives the quality. The reads that cross the whole place have to say the same, without many in between.
        far_off = abs(share - copies / ploidy) > (MIXED if 0 < copies < ploidy else STRAY)
        disagree = copies not in self.copies or (copies == 0 and self.unsure)
        if self.status != "in_graph":
            status = self.status
        elif reads < min_reads or self.blurred >= reads / 4 or far_off or disagree:
            status = "unclear"
        elif self.fits(self.having) and self.fits(self.others):
            return Answer(self.name, "judged", copies, ploidy, self.copies[copies], reads, having)
        else:
            status = "poor_fit"
        return Answer(self.name, status, reads=reads, allele_reads=having)


class Edit(namedtuple("Edit", ["position", "kind", "bases"])):
    """A difference of a sequence from its path: *, + or -, as in the tag `cs`."""

    @property
    def size(self):
        return 1 if self.kind == "*" else len(self.bases)

    @property
    def consumed(self):
        """Bases of the path."""
        return 0 if self.kind == "+" else self.size

    @property
    def order(self):
        """Puts edits that resemble each other in a row."""
        if self.kind != "*" and self.size > 1:
            return self.kind, 1, self.size, self.position
        return self.kind, 0, self.position, self.bases

    def resembles(self, later):
        """Whether an edit that is not before this one is the same difference.

        The aligner can write a longer one anywhere in a repeat, and with a base more or less.
        """
        if self.kind != later.kind or (self.size > 1) != (later.size > 1):
            return False
        if self.size > 1:
            return later.size - self.size <= max(self.size / 10, self.size > 4)
        if self.kind == "*":
            return self.bases == later.bases and self.position == later.position
        return later.position - self.position <= 3


Piece = namedtuple("Piece", ["bases", "start", "end"])  # The part of a path at a call, with its place on the path


class Path:
    """The path of a sequence in the graph. A node is its number and whether it is in its forward direction."""

    def __init__(self, nodes, start, end, quality, edits, sequences):
        self.nodes, self.start, self.end, self.quality, self.edits, self.sequences = nodes, start, end, quality, edits, sequences

    @classmethod
    def read(cls, fields, sequences):
        """The alignment in a line of a GAF file, or None if it has no place, or one on another chromosome."""
        nodes = [(int(number), direction == ">") for direction, number in re.findall(r"([<>])(\d+)", fields[5])]
        if not nodes or not all(number in sequences for number, _ in nodes):
            return None
        position, edits = int(fields[7]), []
        tag, = (field for field in fields[12:] if field.startswith("cs:Z:"))
        for kind, bases in re.findall(r"([:*+-])([0-9A-Za-z]+)", tag[5:]):
            if kind == ":":
                position += int(bases)
            else:
                edits.append(Edit(position, kind, bases.upper()))
                position += edits[-1].consumed
        if fields[4] != "+" or position != int(fields[8]):
            raise RuntimeError("An alignment has another form than vg 1.79.0 gives it")
        return cls(nodes, int(fields[7]), position, int(fields[11]), edits, sequences)

    @cached_property
    def bases(self):
        return "".join(bases for _, bases in self.steps())

    def steps(self):
        for number, forward in self.nodes:
            bases = self.sequences[number]
            yield (number, forward), bases if forward else bases.translate(COMPLEMENT)[::-1]

    def places(self):
        """Each node with its place on the path."""
        end = 0
        for node, bases in self.steps():
            start, end = end, end + len(bases)
            yield node, start, end

    def piece(self, call):
        """The path from one side of a call to the other, or None if the sequence does not reach both sides.

        It has no bases if the path leaves out the reference beside the call, because of another change there.
        """
        enough = FLANK + max(len(call.allele.old), len(call.allele.new))  # A sequence that goes on for so long should have the other side too.
        before = None
        for node, start, end in self.places():
            if node in call.left:
                before, first = start + call.allele.low - call.left[node], call.left[node]
            if node in call.right:
                after, last = end - (call.right[node] - call.allele.high), call.right[node]
                if before is None:
                    return Piece(None, after, after) if after - self.start > enough else None
                if self.start >= before or self.end <= after:
                    return None
                beside = first == max(call.left.values()) and last == min(call.right.values()) and before <= after
                return Piece(self.bases[before:after] if beside else None, before, max(before, after))
        return Piece(None, before, before) if before is not None and self.end - before > enough else None

    def is_slip(self, edit, min_length):
        """Whether an insertion or a deletion only changes the length of a run of one base, as the most frequent mistake of the reads does."""
        if edit.kind == "*" or len(set(edit.bases)) > 1:
            return False
        start = end = edit.position
        while start and self.bases[start - 1] == edit.bases[0]:
            start -= 1
        while end < len(self.bases) and self.bases[end] == edit.bases[0]:
            end += 1
        return end - start >= min_length


def similar(bases, others, tolerance):
    """Whether two alleles differ by no more bases than the tolerance."""
    if bases == others:
        return True
    if not tolerance or bases is None or abs(len(bases) - len(others)) > tolerance:
        return False
    # edlib has no answer for an empty sequence.
    return not bases or not others or edlib.align(bases, others, k=tolerance)["editDistance"] >= 0


def read_alignments(calls, chromosome, min_homopolymer_length):
    """Find each call in the graph, count the reads there, and write the reads for `vg pack`."""
    needed, changed = set(), {}
    for kind, name, fields in alignments():
        needed.update(map(int, re.findall(r"\d+", fields[5])))  # Nothing for a sequence without a place, which has a * as its path
        if kind == "call":
            changed[name] = fields
    sequences = read_graph(calls.values(), chromosome, needed)
    beside = defaultdict(list)  # The calls that each node of the reference is near to
    for name, fields in changed.items():
        calls[name].find(Path.read(fields, sequences))
        for node in calls[name].left.keys() | calls[name].right.keys():
            beside[node].append(name)
    with open("reads.gaf", "w") as output:
        for kind, _, fields in alignments():
            read = Path.read(fields, sequences) if kind == "read" else None
            if read is None:
                continue
            output.write("\t".join(fields) + "\n")
            if read.quality >= MIN_MAPPING_QUALITY:
                # A read has the direction of the reference near its call.
                for name in {name for node in read.nodes for name in beside.get(node, ())}:
                    calls[name].count(read, min_homopolymer_length)


def read_graph(calls, chromosome, needed):
    """The bases of the nodes that are needed. Each call gets the nodes of the reference near it."""
    sequences, lengths = {}, {}
    with subprocess.Popen(["vg", "convert", "--gfa-out", "--drop-haplotypes", "--no-translation", "graph.gbz"], stdout=subprocess.PIPE, text=True) as vg:
        for line in vg.stdout:
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "S":
                number = int(fields[1])
                lengths[number] = len(fields[2])
                if number in needed:
                    sequences[number] = fields[2].upper()
            elif fields[0] == "W" and (fields[1], fields[3]) == ("GRCh38", chromosome):
                walk_reference(calls, int(fields[4]), fields[6], lengths)
    if vg.returncode:
        raise RuntimeError("vg convert failed")
    return sequences


def walk_reference(calls, end, walk, lengths):
    """Give each call its nodes on a path of the reference that starts at a position. A chromosome with a gap in the graph has several."""
    waiting = sorted(calls, key=lambda call: call.allele.window[0], reverse=True)
    near = []
    for step in re.finditer(r"([<>])(\d+)", walk):
        number = int(step[2])
        start, end = end, end + lengths[number]
        while waiting and waiting[-1].allele.window[0] < end:
            near.append(waiting.pop())
        if near:
            near = [call for call in near if call.allele.window[1] > start]
            for call in near:
                call.beside((number, step[1] == ">"), start, end)


def alignments():
    """The kind and the name of each aligned sequence, and its line in the GAF file as fields."""
    with gzip.open("placed.gaf.gz", "rt") as lines:
        for line in lines:
            fields = line.rstrip("\n").split("\t")
            _, kind, name = fields[0].split(":", 2)
            yield kind, name, fields


def one_copy_regions(chromosome, length):
    """The regions of chrX and chrY with one copy, if the sample has one of each. Nothing is assumed about a sample without a clear karyotype."""
    if chromosome not in ("chrX", "chrY"):
        return []
    with open("karyotype.json") as document:
        karyotype = json.load(document)
    if karyotype["schema_version"] != 1:
        raise Refused("karyotype.json has a schema version that this Task does not know")
    with open("par.bed") as lines:
        rows = [line.rstrip("\n").split("\t") for line in lines if line.strip() and not line.startswith(("#", "track", "browser"))]
    both = sorted((int(start), int(end)) for name, start, end, *_ in rows if name == chromosome)
    if not both:
        raise Refused("par.bed must have regions on both chrX and chrY")
    if karyotype["sex_chromosomes"] != "XY":
        return []
    ends = [0, *(end for _, end in both)]
    starts = [*(start for start, _ in both), length]
    return [(start, end) for start, end in zip(ends, starts) if start < end]


def call_variants(chromosome, one_copy, cores):
    """Genotype every place of the graph where the haplotypes differ, also those inside another one, and also where the sample has the reference."""
    with open("ploidy.bed", "w") as output:
        output.writelines(f"{chromosome}\t{start}\t{end}\t1\n" for start, end in one_copy)
    ploidy = ["--ploidy-bed", "ploidy.bed"] if one_copy else []
    subprocess.run(["vg", "pack", "--threads", str(cores), "--xg", "graph.gbz", "--gaf", "reads.gaf", "--min-mapq", str(MIN_MAPPING_QUALITY),
                    "--packs-out", "reads.pack"], check=True)
    with open("variants.vcf", "w") as output:
        subprocess.run(["vg", "call", "--threads", str(cores), "--pack", "reads.pack", "--gbz", "--genotype-snarls", "--all-snarls", "--ref-sample", "GRCh38",
                        "--sample", "sample", *ploidy, "graph.gbz"], check=True, stdout=output)


def read_variants(calls, chromosome, genome, min_genotype_quality):
    """Find each call among the alleles of `vg call`, as the same change of the reference."""
    lows, widest = [call.allele.low for call in calls], max(call.allele.high - call.allele.low for call in calls)
    with open("variants.vcf") as lines:
        for line in lines:
            if line.startswith("#"):
                continue
            contig, position, _, ref, alts, _, status, _, keys, values = line.rstrip("\n").split("\t")
            if contig != chromosome:
                raise RuntimeError("vg call wrote another contig than the one of this job")
            start = int(position) - 1
            end = start + len(ref)
            near = [call for call in calls[bisect_left(lows, start - 1 - widest):bisect_right(lows, end + 1)] if call.allele.high >= start - 1]
            if not near:
                continue
            sample = dict(zip(keys.split(":"), values.split(":")))
            alleles = [ref, *alts.split(",")]
            genotype = [alleles[int(number)] for number in re.split(r"[/|]", sample["GT"]) if number != "."]
            quality = sample.get("GQ", ".")
            sure = status == "PASS" and quality != "." and int(quality) >= min_genotype_quality
            for call in near:
                first, last = min(start, call.allele.low), max(end, call.allele.high)
                around = plain(genome.fetch(chromosome, first, last))
                changed = around[:call.allele.low - first] + call.allele.new + around[call.allele.high - first:]
                copies = sum(similar(around[:start - first] + bases.upper() + around[end - first:], changed, call.tolerance) for bases in genotype)
                if sure:
                    call.copies[copies] = max(call.copies.get(copies, 0), int(quality))
                elif copies:
                    call.unsure = True


start(main)
