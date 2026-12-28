"""Merge the small variants of DeepVariant and longcallD with Aardvark, and carry the structural variants of the consensus along.

It runs in the image, in the directory with its files: NAME.vcf.gz with its index for each callset, raw_calls.tsv, genome.fa, repeats.bed,
karyotype.json, and par.bed. The argument is a JSON document. It writes merged.vcf.gz, mosaic.vcf.gz, and calls.tsv.gz.
"""

import gzip
import json
import re
import subprocess
import sys
from bisect import bisect_left, bisect_right
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import pysam

SMALL_CALLERS = "deepvariant", "longcalld"
SV_CALLERS = "sniffles2", "cutesv", "svpg", "longcalld"
CALLSETS = "deepvariant", "longcalld", "longcalld_sv", "longcalld_mosaic", "consensus"
STRATA = "tandem_repeats", "elsewhere"
# What Aardvark's name for a region with calls of both callers means. It has no name for a region that it gave up.
VERDICTS = {"identical": "agree", "different": "conflict", None: "not_compared"}
WINDOW_FLANK = 100  # Bases of the reference on both sides of a pair that is compared
PASSED = "PASS", "."
SHOWN_BASES = 50  # The table gives the length of a longer allele.
END_MARKER = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")  # The empty last block of a file of bgzip
# GRCh38 leaves a few bases open, such as B for C, G, or T. Some callers copy that letter, and longcallD writes N.
OPEN_BASES = str.maketrans(dict.fromkeys("BDHKMRSVWY", "N"))
REFUSED = 3  # The exit status for a reason that names no person and no variant, so the job log can have it

HEADER = """##FILTER=<ID=PASS,Description="All filters passed">
##INFO=<ID=CALLERS,Number=.,Type=String,Description="Callers that have this variant. In a region where they agree, a caller can write it in another way">
##INFO=<ID=MERGE,Number=1,Type=String,Description="What the comparison of the callsets said: agree, one_caller, conflict, not_compared (Aardvark gave no answer), one_callset (a structural variant that no small variant resembles), bypassed (too long, or without a sequence), or mosaic">
##INFO=<ID=REGION,Number=1,Type=String,Description="Variants that were compared together. In a region with a conflict, two records can be one event">
##INFO=<ID=STRATUM,Number=1,Type=String,Description="Where the small variant is: tandem_repeats or elsewhere">
##INFO=<ID=GENOTYPES,Number=.,Type=String,Description="What each caller says itself, as CALLER:GENOTYPE, with its filter if it is not PASS">
##INFO=<ID=OTHER_COPY,Number=.,Type=String,Description="Records that a caller has together with this one in a single genotype, such as 1/2. So they are on another copy">
##INFO=<ID=OTHER,Number=.,Type=String,Description="Similar calls of the same event that have no record, as CALLER:CONTIG_POSITION_TYPE_LENGTH">
"""
FORMATS = """##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype. A dot is another alternative allele, or an allele that the caller did not state">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality of the genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Reads of each allele">
##FORMAT=<ID=SQ,Number=1,Type=Integer,Description="Quality of the sample having the structural variant at all, by kanpig">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Set of near calls whose alleles the caller ordered. It is not the phase of a whole chromosome">
"""


class Refused(Exception):
    pass


@dataclass(slots=True)
class Row:
    """A line of the table: one allele of an input record, and what became of it."""

    values: tuple
    status: str = ""
    records: list = field(default_factory=list)

    def become(self, status, *records):
        self.status, self.records = status, records

    def line(self):
        return "\t".join([*self.values, self.status, ",".join(record.id for record in self.records) or "."]) + "\n"


@dataclass(slots=True)
class Call:
    """One alternative allele of a small variant. `start` is 0-based. The allele is trimmed and left-aligned."""

    caller: str
    row: Row
    start: int
    ref: str
    alt: str
    quality: str
    genotype: str  # In its own words
    copies: str  # The same for a record with this allele alone
    homozygous: bool  # Also if the sample has one copy there
    measures: tuple

    @property
    def key(self):
        return self.start, self.ref, self.alt

    @property
    def end(self):
        return self.start + len(self.ref)

    @property
    def longer(self):
        return len(self.alt) - len(self.ref)

    @property
    def statement(self):
        return f"{self.caller}:{self.genotype}"


@dataclass(slots=True)
class Sv:
    """A record of the consensus."""

    row: Row
    fields: list
    info: dict
    callers: list
    merge: str = "bypassed"
    genotypes: list = field(default_factory=list)  # Of each caller, in its own words
    copies: list = field(default_factory=list)  # The same without a phase, for the callers that found a copy
    other: list = field(default_factory=list)

    @property
    def start(self):
        return int(self.fields[1]) - 1

    @property
    def end(self):
        return self.start + len(self.fields[3])

    @property
    def alleles(self):
        return plain(self.fields[3]), plain(self.fields[4])

    @property
    def longer(self):
        ref, alt = self.alleles
        return len(alt) - len(ref)

    @property
    def homozygous(self):
        """None if there is no genotype."""
        alleles = split_genotype(self.fields[9].split(":")[0])
        return None if "." in alleles else "0" not in alleles


@dataclass(slots=True)
class Record:
    """A line of an output callset."""

    start: int
    ref: str
    alt: str
    fields: list  # From the quality on
    id: str = ""


@dataclass
class Cluster:
    """Small variants that are so near to each other that they are compared together."""

    calls: list
    start: int
    end: int
    verdict: str | None = None


@dataclass
class Pair:
    """A structural variant, and the small variants of one caller that can be the same event."""

    sv: Sv
    calls: list
    similarity: float | None = None  # None if Aardvark gave no answer
    identical: bool = False

    @property
    def confirms(self):
        """Both sides give the same sequence, on the same number of copies. Several calls that are on one copy each can be on different ones."""
        homozygous = all(call.homozygous for call in self.calls)
        return self.identical and (homozygous or len(self.calls) == 1) and self.sv.homozygous in (None, homozygous)


def main():
    options = json.loads(sys.argv[1])
    genome = pysam.FastaFile("genome.fa")
    lengths = dict(zip(genome.references, genome.lengths))
    Merge(options, genome, lengths).run()


class Merge:
    def __init__(self, options, genome, lengths):
        self.options, self.genome, self.lengths = options, genome, lengths
        self.callsets = {name: pysam.TabixFile(f"{name}.vcf.gz") for name in CALLSETS}
        for name, callset in self.callsets.items():
            with open(f"{name}.vcf.gz", "rb") as file:
                file.seek(-len(END_MARKER), 2)
                if file.read() != END_MARKER:
                    raise Refused(f"The callset {name} is incomplete: it has no end marker")
            if [line for line in callset.header if line.startswith("#CHROM")][0].split("\t")[9:] != [options["sample"]]:
                raise Refused(f"The callset {name} is not of this sample alone")
            if not set(callset.contigs) <= set(lengths):
                raise Refused(f"The callset {name} has a contig that the reference does not have")
        self.one_copy = one_copy_regions(lengths)
        self.repeats = read_regions("repeats.bed")
        self.raw_sv_calls, self.sv_genotypes = read_raw_calls()
        self.read, self.numbers = Counter(), Counter()
        self.regions = self.kept = 0

    def run(self):
        contigs = "".join(f"##contig=<ID={name},length={length}>\n" for name, length in self.lengths.items())
        with (pysam.BGZFile("merged.vcf.gz", "w") as merged, pysam.BGZFile("mosaic.vcf.gz", "w") as mosaic, pysam.BGZFile("calls.tsv.gz", "w") as table):
            self.outputs = {"v": merged, "m": mosaic}
            self.table = table
            names = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", self.options["sample"]]) + "\n"
            write(merged, "##fileformat=VCFv4.2\n", contigs, *self.definitions("INFO", "consensus"), HEADER, FORMATS, names)
            write(mosaic, "##fileformat=VCFv4.2\n", contigs, *self.definitions("(?:INFO|FILTER|FORMAT)", "longcalld_mosaic"), HEADER, names)
            write(table, "callset\tcontig\tposition\tid\tref\talt\tfilter\tgenotype\tstatus\trecord\n")
            for contig in self.lengths:
                if any(contig in callset.contigs for callset in self.callsets.values()):
                    self.merge_contig(contig)
        self.check_the_numbers()

    def definitions(self, kinds, *callsets):
        """The header lines of the callsets that define a field, each once, without those that the output defines itself."""
        found = {}
        for callset in callsets:
            for line in self.callsets[callset].header:
                match = re.match(rf"##{kinds}=<ID=([^,]+),", line)
                if match and f"=<ID={match[1]}," not in HEADER:
                    found.setdefault(line.split(",")[0], f"{line}\n")
        return found.values()

    def check_the_numbers(self):
        """Compare with the number of lines in each file, which nothing above has used."""
        for name in CALLSETS:
            with gzip.open(f"{name}.vcf.gz") as lines:
                if sum(not line.startswith(b"#") for line in lines) != self.read[name]:
                    raise Refused(f"The numbers do not add up: not every record of the callset {name} was read. Its index can be of another file")
        if self.kept != self.numbers["v"]:
            raise Refused("The numbers do not add up: the callset has another number of records than the table")

    # Reading

    def fetch(self, callset, contig):
        """The records of a callset on one contig, as fields."""
        if contig not in self.callsets[callset].contigs:
            return
        for line in self.callsets[callset].fetch(contig):
            self.read[callset] += 1
            yield line.split("\t")

    def read_small(self, callset, contig, sequence, said, sv_statuses=None):
        """The small variants that one caller called, or its mosaic records.

        `said` gets what the caller says about an allele that it does not call. `sv_statuses` has the row of the consensus for each allele of
        longcallD's structural variants. The alleles that are too short for the consensus are small variants.
        """
        caller = callset.partition("_")[0]
        calls, mosaic = [], []
        for fields in self.fetch(callset, contig):
            _, position, name, ref, alts, _, status, _, keys, values = fields
            sample = dict(zip(keys.split(":"), values.split(":")))
            genotype = sample.get("GT", ".")
            called = []
            if (status == "MOSAIC") != (callset == "longcalld_mosaic"):
                raise Refused(f"The callset {callset} has germline and mosaic variants mixed up")
            if status == "MOSAIC":
                mosaic.append(mosaic_record(fields))
            for number, alt in enumerate(alts.split(","), start=1):
                is_sv = sv_statuses is not None and next(sv_statuses, None) != (position, "too_short")
                row = Row((callset, contig, position, name, shown(ref), shown(alt), status, genotype), status_of(status, genotype, number, alt, is_sv))
                self.rows.append(row)
                if row.status == "mosaic":
                    row.records = [mosaic[-1]]
                if is_sv or alt == "*":
                    continue
                call = self.small_call(caller, row, contig, sequence, fields, sample, number)
                if row.status:
                    said[caller, *call.key] = call.statement if status in PASSED else f"{call.statement}:{status}"
                else:
                    calls.append(call)
                    called.append(row)
            if len(called) == 2 and not self.has_one_copy(contig, int(position) - 1):
                self.on_two_copies.append(called)
        return calls, mosaic

    def small_call(self, caller, row, contig, sequence, fields, sample, number):
        start, ref, alt = int(fields[1]) - 1, plain(fields[3]), plain(fields[4].split(",")[number - 1])
        if not re.fullmatch("[ACGTN]+", alt):
            raise Refused(f"The callset of {caller} has an allele without a sequence")
        if sequence[start:start + len(ref)] != ref:
            raise Refused(f"The callset of {caller} is not of this reference")
        genotype = sample.get("GT", ".")
        one_copy = self.has_one_copy(contig, start)
        homozygous = set(split_genotype(genotype)) == {str(number)}
        reads = sample.get("AD", ".").split(",")
        reads = f"{reads[0]},{reads[number]}" if len(reads) > number else "."
        return Call(caller, row, *normalize(start, ref, alt, sequence), fields[5], genotype, without_phase(genotype, number, one_copy), homozygous or one_copy,
                    (sample.get("GQ", "."), sample.get("DP", "."), reads))

    def has_one_copy(self, contig, start):
        return overlaps(self.one_copy.get(contig), start, start + 1)

    def read_svs(self, contig):
        svs = []
        for fields in self.fetch("consensus", contig):
            _, position, name, ref, alt, _, status, info, _, values = fields
            row = Row(("consensus", contig, position, name, shown(ref), shown(alt), status, values.split(":")[0]))
            self.rows.append(row)
            info = dict(item.partition("=")[::2] for item in info.split(";"))
            sv = Sv(row, fields, info, [caller for caller in SV_CALLERS if caller.upper() in info])
            sv.genotypes.append(f"kanpig:{values.split(':')[0]}")
            for genotype in self.sv_genotypes.get(name, []):
                sv.genotypes.append(f"longcalld:{genotype}")
                sv.copies.append(without_phase(genotype, min(found_alleles(genotype)), self.has_one_copy(contig, sv.start)))
            if re.fullmatch("[ACGTNacgtn]+", alt) and sv.longer and abs(sv.longer) < self.options["max_compared_length"]:
                sv.merge = "one_callset"
            svs.append(sv)
        return svs

    # Merging

    def merge_contig(self, contig):
        sequence = plain(self.genome.fetch(contig))
        self.rows, said = [], {}
        self.on_two_copies = []  # The rows of two alleles that a caller has in one genotype
        small = [self.read_small("deepvariant", contig, sequence, said), self.read_small("longcalld", contig, sequence, said),
                 self.read_small("longcalld_sv", contig, sequence, said, iter(self.raw_sv_calls.get(contig, []))),
                 self.read_small("longcalld_mosaic", contig, sequence, said)]
        calls = [call for found, _ in small for call in found]
        svs = self.read_svs(contig)

        records = self.join_same_events(contig, sequence, svs, calls)
        clusters = self.cluster([call for call in calls if not call.row.status])
        for stratum in STRATA:
            self.compare(contig, sequence, stratum, [cluster for cluster in clusters if self.stratum(contig, cluster) == stratum])
        for cluster in clusters:
            records += self.small_records(contig, cluster, said)
        records += [self.sv_record(sv) for sv in svs if not sv.row.status]
        records = self.name_records("v", records)
        self.name_other_copies(records)
        self.write_records("v", contig, records)
        self.write_records("m", contig, self.name_records("m", [record for _, found in small for record in found]))
        for row in self.rows:
            if not row.status:
                raise Refused("The numbers do not add up: a call has no status in the table")
            self.kept += row.status == "kept"
            write(self.table, row.line())

    def join_same_events(self, contig, sequence, svs, calls):
        """Find the events that one caller wrote as a small variant, and another as a structural variant. An event near the limit of 50 bases can be both."""
        records = []
        for sv, pairs in self.choose(sequence, svs, calls):
            alleles = {tuple(call.key for call in pair.calls) for pair in pairs}
            if len(pairs) == 2 and len(alleles) == 1 and not pairs[0].identical:
                records += self.small_stands(contig, sv, pairs)
            else:
                records.append(self.sv_stands(contig, sv, pairs))
        return records

    def small_stands(self, contig, sv, pairs):
        """Both small-variant callers wrote the same calls, so those stand for the event."""
        other = [event_name(caller, contig, sv) for caller in sv.callers]
        records = []
        for same in zip(*(pair.calls for pair in pairs)):
            record = small_record(same, SMALL_CALLERS, "conflict", sv.fields[2], other=other)
            same[0].row.become("kept", record)
            same[1].row.become("same_allele", record)
            records.append(record)
        sv.row.become("same_event", *records)
        return records

    def sv_stands(self, contig, sv, pairs):
        for pair in pairs:
            sv.genotypes += [call.statement for call in pair.calls]
            # Several calls that are on one copy each can be on different ones.
            sv.copies.append(pair.calls[0].copies if len(pair.calls) == 1 or all(call.homozygous for call in pair.calls) else "./1")
            if pair.identical:
                sv.callers.append(pair.calls[0].caller)
            else:
                sv.other += [event_name(call.caller, contig, call) for call in pair.calls]
        if all(pair.confirms for pair in pairs):
            sv.merge = "agree"
        elif any(pair.similarity is None for pair in pairs):
            sv.merge = "not_compared"
        else:
            sv.merge = "conflict"
        record = self.sv_record(sv)
        for pair in pairs:
            for call in pair.calls:
                call.row.become("same_event", record)
        return record

    def choose(self, sequence, svs, calls):
        """The structural variants with the small calls that are the same event: one pair for each caller, and no call twice."""
        pairs = self.candidates(svs, calls)
        for pair in pairs:
            if same_sequence(sequence, pair):
                pair.identical, pair.similarity = True, 1
        self.measure_similarity(sequence, [pair for pair in pairs if not pair.identical])
        chosen, used = {}, set()
        for pair in sorted(pairs, key=lambda pair: (not pair.identical, len(pair.calls) > 1, -(pair.similarity or 0))):
            taken = {(id(pair.sv), pair.calls[0].caller), *map(id, pair.calls)}
            if (pair.similarity is None or pair.similarity >= self.options["min_sequence_similarity"]) and not taken & used:
                used |= taken
                chosen.setdefault(id(pair.sv), (pair.sv, []))[1].append(pair)
        return chosen.values()

    def candidates(self, svs, calls):
        """Every structural variant with each small variant near it that adds or removes a similar number of bases, or with several of them in a row.

        longcallD's own small variants are other events than its structural variants, and so are the same alleles of DeepVariant.
        """
        own = {call.key for call in calls if call.caller == "longcalld"}
        pairs = []
        for caller in SMALL_CALLERS:
            for inserted in (True, False):
                small = sorted((call for call in calls if call.caller == caller and call.longer and (call.longer > 0) == inserted), key=lambda call: call.start)
                starts = [call.start for call in small]
                for sv in svs:
                    if sv.merge != "one_callset" or (sv.longer > 0) != inserted or caller in sv.callers:
                        continue
                    near = small[bisect_left(starts, sv.start - self.options["max_distance"]):bisect_right(starts, sv.start + self.options["max_distance"])]
                    if "longcalld" in sv.callers:
                        near = [call for call in near if call.key not in own]
                    rows = [[call] for call in near] + [cluster.calls for cluster in self.cluster(near) if len(cluster.calls) > 1]
                    for row in rows:
                        lengths = sorted((abs(sum(call.longer for call in row)), abs(sv.longer)))
                        if lengths[0] / lengths[1] >= self.options["min_sequence_similarity"]:
                            pairs.append(Pair(sv, row))
        return pairs

    def measure_similarity(self, sequence, pairs):
        """Let Aardvark count the changed bases that both sides of a pair have. Each pair gets its own small piece of the reference."""
        if not pairs:
            return
        directory = Path("pairs")
        directory.mkdir(exist_ok=True)
        lengths, sides = {}, ([], [])
        with open(directory / "genome.fa", "w") as fasta:
            for number, pair in enumerate(pairs):
                start = max(0, min(pair.sv.start, *(call.start for call in pair.calls)) - WINDOW_FLANK)
                window = sequence[start:max(pair.sv.end, *(call.end for call in pair.calls)) + WINDOW_FLANK]
                lengths[str(number)] = len(window)
                fasta.write(f">{number}\n{window}\n")
                sides[0].append((number, pair.sv.start - start, *pair.sv.alleles, "1/1"))
                sides[1].extend((number, call.start - start, call.ref, call.alt, "1/1") for call in pair.calls)
        write_calls(directory / "sv.vcf", lengths, sides[0])
        write_calls(directory / "small.vcf", lengths, sides[1])
        (directory / "regions.bed").write_text("".join(f"{name}\t0\t{length}\n" for name, length in lengths.items()))
        run("aardvark", "compare", "--reference", directory / "genome.fa", "--truth-vcf", directory / "sv.vcf.gz", "--query-vcf", directory / "small.vcf.gz",
            "--regions", directory / "regions.bed", "--output-dir", directory / "output", "--output-debug", directory / "debug",
            "--min-variant-gap", max(lengths.values()), "--threads", self.options["cores"])
        with gzip.open(directory / "debug" / "region_summary.tsv.gz", "rt") as lines:
            names, *rows = [line.rstrip("\n").split("\t") for line in lines if not line.startswith("##")]
        for row in rows:
            row = dict(zip(names, row, strict=True))
            if row["comparison"] == "BASEPAIR":
                pairs[int(row["coordinates"].partition(":")[0])].similarity = min(float(row["metric_recall"] or 0), float(row["metric_precision"] or 0))

    def cluster(self, calls):
        """Aardvark's own rule: a new region starts at a variant that is `min_variant_gap` bases or more after the end of all before it."""
        clusters = []
        for call in sorted(calls, key=lambda call: call.start):
            if not clusters or call.start >= clusters[-1].end + self.options["min_variant_gap"]:
                clusters.append(Cluster([], call.start, call.end))
            clusters[-1].calls.append(call)
            clusters[-1].end = max(clusters[-1].end, call.end)
        return clusters

    def stratum(self, contig, cluster):
        """A whole cluster has one stratum, because Aardvark leaves out a variant that crosses the edge of a region."""
        return STRATA[0] if overlaps(self.repeats.get(contig), cluster.start, cluster.end) else STRATA[1]

    def compare(self, contig, sequence, stratum, clusters):
        """Let Aardvark compare both callers in each cluster of a stratum."""
        if not clusters:
            return
        directory = Path(stratum)
        directory.mkdir(exist_ok=True)
        lead = self.options[f"{stratum}_lead"]
        order = [lead, *(caller for caller in SMALL_CALLERS if caller != lead)]
        (directory / "genome.fa").write_text(f">{contig}\n{sequence}\n")
        for caller in order:
            write_calls(directory / f"{caller}.vcf", {contig: len(sequence)}, (
                (contig, call.start, call.ref, call.alt, "1/1" if call.homozygous else "0/1") for cluster in clusters for call in cluster.calls
                if call.caller == caller))
        (directory / "regions.bed").write_text("".join(f"{contig}\t{cluster.start}\t{cluster.end}\n" for cluster in clusters))
        run("aardvark", "merge", "--reference", directory / "genome.fa", *(item for caller in order for item in ("--input-vcf", directory / f"{caller}.vcf.gz")),
            *(item for caller in order for item in ("--vcf-tag", caller)), "--regions", directory / "regions.bed", "--output-vcfs", directory / "output",
            "--output-summary", directory / "summary.tsv", "--merge-strategy", "no_conflict", "--min-variant-gap", self.options["min_variant_gap"],
            "--threads", self.options["cores"])
        verdicts = {}
        for name in ("regions", "failed_regions"):
            with gzip.open(directory / "output" / f"{name}.bed.gz", "rt") as lines:
                for line in lines:
                    _, start, end, region = line.rstrip("\n").split("\t")
                    verdicts[int(start), int(end)] = region.rpartition("_")[0]
        flank = self.options["min_variant_gap"]
        for cluster in clusters:
            cluster.verdict = verdicts.pop((max(0, cluster.start - flank), min(len(sequence), cluster.end + flank)), None)
        with open(directory / "summary.tsv") as lines:
            rows = [line.rstrip("\n").split("\t") for line in lines if not line.startswith("##")]
        loaded = sum(int(count) for row in rows[1:] for count in row[-2:])
        if verdicts or loaded != sum(len(cluster.calls) for cluster in clusters if cluster.verdict):
            raise Refused("The numbers do not add up: Aardvark did not compare the calls that it was given")

    def small_records(self, contig, cluster, said):
        """The records of a cluster, of which each allele has one at most."""
        self.regions += 1
        region, stratum = f"r{self.regions}", self.stratum(contig, cluster)
        lead = self.options[f"{stratum}_lead"]
        callers = sorted({call.caller for call in cluster.calls}, key=lambda caller: (caller != lead, caller))
        merge = "one_caller" if len(callers) == 1 else VERDICTS[cluster.verdict]
        by_allele = {}
        for call in sorted(cluster.calls, key=lambda call: callers.index(call.caller)):
            by_allele.setdefault(call.key, []).append(call)
        records = {}
        for key, same in by_allele.items():
            if merge != "agree":
                records[key] = small_record(same, list(dict.fromkeys(call.caller for call in same)), merge, region, stratum, said)
            elif same[0].caller == callers[0]:
                records[key] = small_record(same, callers, merge, region, stratum, said)
        for key, same in by_allele.items():
            for call in same:
                if key not in records:
                    call.row.become("same_sequence", *records.values())
                else:
                    call.row.become("kept" if call is same[0] else "same_allele", records[key])
        return records.values()

    def sv_record(self, sv):
        info = sv.info | {"CALLERS": ",".join(sv.callers), "MERGE": sv.merge, "GENOTYPES": ",".join(sv.genotypes)}
        if sv.other:
            info["OTHER"] = ",".join(sv.other)
        keys, values = sv.fields[8:]
        # Where kanpig found no copy, the genotype of another caller stands in. The measures are not about that one.
        if sv.copies and not found_alleles(values.split(":")[0]):
            values = ":".join([sv.copies[0], *"." * keys.count(":")])
        record = Record(sv.start, sv.fields[3], sv.fields[4], [*sv.fields[5:7], info_text(info), keys, values], sv.fields[2])
        sv.row.become("kept", record)
        return record

    def name_records(self, prefix, records):
        """Put the records in order, and give an ID to each that has none."""
        records = sorted(records, key=lambda record: (record.start, record.ref, record.alt))
        for record in records:
            self.numbers[prefix] += 1
            record.id = record.id or f"{prefix}{self.numbers[prefix]}"
        return records

    def name_other_copies(self, records):
        """Two alleles of one genotype become two records. Let each name the other one, if both are still what the caller wrote."""
        others = {}
        for rows in self.on_two_copies:
            if all(row.status in ("kept", "same_allele", "same_event") and len(row.records) == 1 for row in rows):
                first, second = (row.records[0].id for row in rows)
                if first != second:
                    others.setdefault(first, set()).add(second)
                    others.setdefault(second, set()).add(first)
        for record in records:
            if record.id in others:
                record.fields[2] += f";OTHER_COPY={','.join(sorted(others[record.id]))}"

    def write_records(self, prefix, contig, records):
        for record in records:
            write(self.outputs[prefix], "\t".join([contig, str(record.start + 1), record.id, record.ref, record.alt, *record.fields]) + "\n")


def status_of(status, genotype, number, alt, is_sv):
    """What becomes of an allele that is not merged. It is empty for a small variant that its caller called."""
    if status == "MOSAIC":
        return "mosaic"
    if is_sv:
        return "structural_variant"
    if alt == "*":
        return "spanning_deletion"
    if status not in PASSED or str(number) not in split_genotype(genotype):
        return "not_a_call"
    return ""


def mosaic_record(fields):
    """The record of the caller with nothing changed but its ID, and with two fields more."""
    _, position, _, ref, alts, quality, status, info, keys, values = fields
    own = "CALLERS=longcalld;MERGE=mosaic"
    return Record(int(position) - 1, ref, alts, [quality, status, own if info == "." else f"{info};{own}", keys, values])


def small_record(calls, callers, merge, region, stratum="", said=None, other=()):
    """A record for calls of the same allele. The first one gives the genotype and the measures."""
    first = calls[0]
    genotypes = [call.statement for call in calls]
    genotypes += [said[caller, *first.key] for caller in SMALL_CALLERS if said and (caller, *first.key) in said]
    info = {"CALLERS": ",".join(callers), "MERGE": merge, "REGION": region, "STRATUM": stratum, "GENOTYPES": ",".join(genotypes), "OTHER": ",".join(other)}
    info = info_text({key: value for key, value in info.items() if value})
    return Record(first.start, first.ref, first.alt, [first.quality, ".", info, "GT:GQ:DP:AD", ":".join([first.copies, *first.measures])])


def event_name(caller, contig, call):
    return f"{caller}:{contig}_{call.start + 1}_{'INS' if call.longer > 0 else 'DEL'}_{abs(call.longer)}"


def one_copy_regions(lengths):
    """The regions of chrX and chrY with one copy, if the sample has one of each. Nothing is assumed about a sample without a clear karyotype."""
    present = [name for name in ("chrX", "chrY") if name in lengths]
    if not present:
        return {}
    with open("karyotype.json") as document:
        karyotype = json.load(document)
    if karyotype["schema_version"] != 1:
        raise Refused("karyotype.json has a schema version that this Task does not know")
    both = read_regions("par.bed")
    if not set(present) <= set(both):
        raise Refused("par.bed must have regions on both chrX and chrY")
    if karyotype["sex_chromosomes"] != "XY":
        return {}
    regions = {}
    for name in present:
        starts, ends = both[name]
        regions[name] = [0, *ends], [*starts, lengths[name]]
    return regions


def read_regions(path):
    """The regions of a BED file by contig, as the sorted starts and ends of regions that do not touch."""
    found = {}
    with open(path) as lines:
        for line in lines:
            if line.strip() and not line.startswith(("#", "track", "browser")):
                name, start, end = line.rstrip("\n").split("\t")[:3]
                found.setdefault(name, []).append((int(start), int(end)))
    regions = {}
    for name, intervals in found.items():
        starts, ends = regions[name] = [], []
        for start, end in sorted(intervals):
            if ends and start <= ends[-1]:
                ends[-1] = max(ends[-1], end)
            else:
                starts.append(start)
                ends.append(end)
    return regions


def overlaps(regions, start, end):
    if not regions:
        return False
    starts, ends = regions
    first = bisect_right(ends, start)
    return first < len(starts) and starts[first] < end


def read_raw_calls():
    """What the table of the consensus says about the calls of longcallD.

    The first result has the position and the status of each, by contig, in the order of its own callset. The second one has the genotypes of
    those that support a record of the consensus, by the ID of the record.
    """
    calls, genotypes = {}, {}
    with open("raw_calls.tsv") as lines:
        names = next(lines).rstrip("\n").split("\t")
        for line in lines:
            row = dict(zip(names, line.rstrip("\n").split("\t"), strict=True))
            if row["caller"] == "longcalld":
                calls.setdefault(row["contig"], []).append((row["position"], row["status"]))
                if row["status"] == "supports" and found_alleles(row["genotype"]):
                    genotypes.setdefault(row["consensus"], []).append(row["genotype"])
    return calls, genotypes


def split_genotype(genotype):
    return re.split(r"[/|]", genotype)


def found_alleles(genotype):
    """The alternative alleles in a genotype, without the reference and the missing ones."""
    return set(split_genotype(genotype)) - {"0", "."}


def without_phase(genotype, number, one_copy):
    """The genotype of one allele alone. In `./1`, the other copy has another alternative allele, or it is not known."""
    alleles = set(split_genotype(genotype))
    if alleles == {str(number)}:
        return "1" if one_copy else "1/1"
    return "0/1" if alleles == {"0", str(number)} else "./1"


def normalize(start, ref, alt, sequence):
    """Trim an allele and move it to the left as far as it goes, as `bcftools norm` does."""
    while ref[-1] == alt[-1] and (min(len(ref), len(alt)) > 1 or start):
        if min(len(ref), len(alt)) == 1:
            start -= 1
            ref, alt = sequence[start] + ref, sequence[start] + alt
        ref, alt = ref[:-1], alt[:-1]
    same = 0
    while same < min(len(ref), len(alt)) - 1 and ref[same] == alt[same]:
        same += 1
    return start + same, ref[same:], alt[same:]


def same_sequence(sequence, pair):
    """Whether both sides of a pair change the reference to the same bases."""
    start = min(pair.sv.start, *(call.start for call in pair.calls))
    end = max(pair.sv.end, *(call.end for call in pair.calls))
    small = changed(sequence, start, end, [call.key for call in pair.calls])
    return small is not None and small == changed(sequence, start, end, [(pair.sv.start, *pair.sv.alleles)])


def changed(sequence, start, end, alleles):
    """The bases from start to end with the alleles in place, or None if two of them exclude each other."""
    pieces = []
    for position, ref, alt in alleles:
        same = next((number for number, (one, other) in enumerate(zip(ref, alt)) if one != other), min(len(ref), len(alt)))
        if position + same < start:
            return None
        pieces += [sequence[start:position + same], alt[same:]]
        start = position + len(ref)
    return "".join([*pieces, sequence[start:end]])


def plain(bases):
    """The bases in upper case, with N for each one that the reference leaves open."""
    return bases.upper().translate(OPEN_BASES)


def shown(allele):
    return allele if len(allele) <= SHOWN_BASES else f"{len(allele)}_bases"


def info_text(info):
    return ";".join(f"{key}={value}" if value else key for key, value in info.items())


def write_calls(path, lengths, calls):
    """A callset for Aardvark, compressed and with an index."""
    with open(path, "w") as output:
        output.write("##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID={name},length={length}>\n" for name, length in lengths.items()))
        output.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        output.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "sample"]) + "\n")
        output.writelines(f"{contig}\t{start + 1}\t.\t{ref}\t{alt}\t.\t.\t.\tGT\t{genotype}\n" for contig, start, ref, alt, genotype in calls)
    pysam.tabix_index(str(path), preset="vcf", force=True)


def write(output, *texts):
    output.write("".join(texts).encode())


def run(*command):
    subprocess.run(list(map(str, command)), check=True, stdout=sys.stderr)


if __name__ == "__main__":
    try:
        main()
    except Refused as reason:
        print(reason, file=sys.stderr)
        sys.exit(REFUSED)
