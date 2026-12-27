"""Group the structural variants that several callers found in one sample, and let kanpig genotype one call of each group.

It runs in the image, in the directory with its files: CALLER.vcf.gz for each caller, genome.fa, alignment.bam, karyotype.json, and par.bed.
The argument is a JSON document. It writes consensus.vcf and raw_calls.tsv.
"""

import gzip
import json
import re
import subprocess
import sys
from dataclasses import dataclass

import pysam

# What each caller finds a variant with. Callers with the same one make the same mistakes, so they are not independent.
ERROR_MODES = {"sniffles2": "read_signatures", "cutesv": "read_signatures", "svpg": "read_signatures", "longcalld": "phased_consensus"}
CALLERS = list(ERROR_MODES)
# The types that a caller can report with an alignment to the reference. BND_SAME is a breakend that keeps the direction of both pieces.
# Sniffles2 2.8.1 lost it by a fault, issue 612 of Sniffles.
CAN_CALL = {
    "sniffles2": {"DEL", "INS", "DUP", "INV", "BND"},
    "cutesv": {"DEL", "INS", "DUP", "INV", "BND", "BND_SAME"},
    "svpg": {"DEL", "INS"},
    "longcalld": {"DEL", "INS"},
}
# The call that describes a group is the first one of these callers. longcallD's sequence is a consensus of the reads of one haplotype.
DESCRIBES = ["longcalld", "sniffles2", "cutesv", "svpg"]
BREAKEND = re.compile(r"(?P<before>[^\[\]]*)(?P<bracket>[\[\]])(?P<contig>.+):(?P<position>[0-9]+)[\[\]](?P<after>[^\[\]]*)")
GENOTYPE_FIELDS = "GT", "GQ", "SQ", "PS", "DP", "AD"

HEADER = """##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Difference in length between REF and ALT alleles">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant described in this record">
##INFO=<ID=DUPLICATED,Number=2,Type=Integer,Description="For an insertion that is a second copy of the bases beside it: the first and the last of these bases, so it is a duplication of them">
##INFO=<ID=SNIFFLES2,Number=.,Type=String,Description="Calls of Sniffles2 that support this one, by their ID in its own callset">
##INFO=<ID=CUTESV,Number=.,Type=String,Description="Calls of cuteSV that support this one, by their ID in its own callset">
##INFO=<ID=SVPG,Number=.,Type=String,Description="Calls of SVPG that support this one, by their ID in its own callset">
##INFO=<ID=LONGCALLD,Number=.,Type=String,Description="Calls of longcallD that support this one, as CONTIG_POSITION_TYPE_LENGTH, because it gives no ID">
##INFO=<ID=ERROR_MODES,Number=.,Type=String,Description="The independent kinds of evidence. Sniffles2, cuteSV, and SVPG are one, read_signatures, and longcallD is phased_consensus">
##INFO=<ID=CALLED_AS,Number=.,Type=String,Description="The types that the supporting calls have in their own callsets">
##INFO=<ID=REJECTED,Number=.,Type=String,Description="Similar calls that do not support this one, because their own caller filtered them or gave them the genotype of the reference, as CALLER:ID">
##INFO=<ID=CANNOT_CALL,Number=.,Type=String,Description="Callers that cannot report this type of variant, so their silence says nothing">
##INFO=<ID=KANPIG,Number=1,Type=String,Description="What kanpig found: alternate, reference, no_answer, or not_tried. It is not evidence for or against the call">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype of kanpig">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Phred-scaled quality of the genotype, by kanpig">
##FORMAT=<ID=SQ,Number=1,Type=Integer,Description="Phred-scaled quality of the sample having the variant at all, by kanpig">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Set of near calls whose alleles kanpig ordered. It is not the phase of a whole chromosome">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Reads that kanpig used">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Reads of kanpig for each allele">
"""


REFUSED = 3  # The exit status for a reason that names no person and no variant, so the job log can have it


class Refused(Exception):
    pass


@dataclass
class Call:
    """One alternative allele of one record. `raw_position` and `raw_contig` are those of the record, also if a breakend was turned around."""

    caller: str
    id: str
    contig: str
    position: int
    ref: str
    alt: str
    type: str
    length: int | None
    end: int
    filter: str
    genotype: str
    supports: bool
    raw_contig: str
    raw_position: int
    place: tuple = ()  # The number of the contig, and the position

    @property
    def key(self):
        return self.caller, self.id

    @property
    def has_sequence(self):
        return self.type in ("INS", "DEL") and not self.alt.startswith("<")

    @property
    def kind(self):
        """The type, which also tells apart the breakends that not every caller can report."""
        keeps_direction = self.type == "BND" and ("[" in self.alt) == (self.alt[0] not in "[]")
        return "BND_SAME" if keeps_direction else self.type


@dataclass
class Group:
    """Calls of one event. `best` describes it, and stays None if no call of enough length supports it."""

    calls: list
    best: Call | None = None
    id: str = "."
    kanpig: str = "not_tried"
    genotype: tuple = ("./.", ".", ".", ".", ".", ".")

    def choose_best(self, min_length):
        """Prefer a call with a sequence, and an inversion to its breakends."""
        enough = [call for call in self.calls if call.supports and call.type != "OTHER" and (call.length is None or call.length >= min_length)]
        self.best = min(enough, default=None, key=lambda call: (not call.has_sequence, call.type == "BND", DESCRIBES.index(call.caller)))


def read_calls(caller, sample, order, genome):
    """The calls of one caller, one for each alternative allele."""
    seen = set()
    with gzip.open(f"{caller}.vcf.gz", "rt") as lines:
        for line in lines:
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM") and fields[9:] != [sample]:
                raise Refused(f"The callset of {caller} is not of this sample alone")
            if line.startswith("#"):
                continue
            contig, position, name, ref, alts, _, status, info, keys, values = fields
            info = dict(field.partition("=")[::2] for field in info.split(";"))
            genotype = dict(zip(keys.split(":"), values.split(":"))).get("GT", ".")
            for number, alt in enumerate(alts.split(","), start=1):
                kind, length, end = measure(int(position), ref, alt, info)
                found = set(re.split(r"[/|]", genotype)) - {"."}
                supports = status in ("PASS", ".") and (not found or str(number) in found)
                identifier = name if name != "." and "," not in alts else f"{contig}_{position}_{kind}_{length or 0}"
                unique, copy = identifier, 1
                while unique in seen:
                    copy += 1
                    unique = f"{identifier}.{copy}"
                seen.add(unique)
                call = Call(caller, unique, contig, int(position), allowed(ref), alt, kind, length, end, status, genotype, supports, contig, int(position))
                yield orient(call, order, genome)


def allowed(bases):
    """The bases in capital letters. GRCh38 has a few letters such as M that VCF does not allow, and they become N."""
    return re.sub("[^ACGTN]", "N", bases.upper())


def measure(position, ref, alt, info):
    """The type, the length, and the end of an allele. The length is None if the caller does not know it."""
    if "[" in alt or "]" in alt or alt.strip(".") != alt:  # A breakend with an unknown other side has a dot.
        return "BND", None, position
    if alt.startswith("<"):
        kind = alt[1:-1].partition(":")[0]
        stated = info.get("SVLEN", ".").lstrip("-")
        end = int(info.get("END", position))
        length = int(stated) if stated.isdigit() and int(stated) else end - position
        return kind, length or None, position if kind == "INS" else position + length
    longer = len(alt) - len(ref)
    if longer == 0:
        kind = "OTHER"
    else:
        kind = "INS" if longer > 0 else "DEL"
    return kind, abs(longer), position + len(ref) - 1


def orient(call, order, genome):
    """Describe a breakend from the side that comes first in the reference. Every caller chooses another side."""
    call.place = order[call.contig], call.position
    mate = BREAKEND.fullmatch(call.alt)
    if mate is None:
        if not call.alt.startswith("<"):
            call.alt = re.sub("[A-Za-z]+", lambda bases: allowed(bases[0]), call.alt)
        return call
    here, there = (call.contig, call.position), (mate["contig"], int(mate["position"]))
    bracket, base_first = mate["bracket"], bool(mate["before"])
    if (order[there[0]], there[1]) < call.place:
        here, there = there, here
        if (bracket == "[") == base_first:
            bracket, base_first = "]" if bracket == "[" else "[", not base_first
    call.contig, call.position = here
    call.place, call.end = (order[call.contig], call.position), call.position
    call.ref = allowed(genome.fetch(call.contig, call.position - 1, call.position))
    other_side = f"{bracket}{there[0]}:{there[1]}{bracket}"
    call.alt = call.ref + other_side if base_first else other_side + call.ref
    return call


def compare(calls, contigs, options, name):
    """Let Truvari group calls of comparable types. A group has one call that all the others are similar to."""
    calls = sorted(calls, key=lambda call: call.place)
    if not calls:
        return []
    with open(f"{name}.vcf", "w") as output:
        output.write("##fileformat=VCFv4.2\n" + contig_lines(contigs) + HEADER)
        output.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *CALLERS]) + "\n")
        for number, call in enumerate(calls):
            info = f"SVTYPE={call.type}" + (f";SVLEN={call.length};END={call.end}" if call.length else "")
            present = ["1/1" if caller == call.caller else "0/0" for caller in CALLERS]
            output.write("\t".join([call.contig, str(call.position), str(number), call.ref, call.alt, ".", ".", info, "GT", *present]) + "\n")
    pysam.tabix_index(f"{name}.vcf", preset="vcf", force=True)
    run("truvari", "collapse", "--input", f"{name}.vcf.gz", "--output", f"{name}.kept.vcf", "--removed-output", f"{name}.removed.vcf",
        "--reference", "genome.fa", "--keep", "first", "--no-consolidate", "--sizemin", "1", "--sizemax", "-1", "--refdist", options["max_distance"],
        "--pctseq", options["min_sequence_similarity"], "--pctsize", options["min_size_similarity"], "--bnddist", options["max_breakend_distance"],
        *(["--decompose"] if name == "junctions" else ["--dup-to-ins", "--gt", "all"]))
    groups = {}
    for key, path in (("CollapseId", f"{name}.kept.vcf"), ("MatchId", f"{name}.removed.vcf")):
        for fields in records(path):
            # A call that is like no other has no CollapseId.
            group = info_of(fields).get(key, f"alone {fields[2]}")
            groups.setdefault(group, []).append(calls[int(fields[2])])
    if sum(map(len, groups.values())) != len(calls):
        raise RuntimeError(f"Truvari returned another number of calls than the {len(calls)} of {name}.vcf")
    return list(groups.values())


def info_of(fields):
    return dict(field.partition("=")[::2] for field in fields[7].split(";"))


def records(path):
    with open(path) as lines:
        return [line.rstrip("\n").split("\t") for line in lines if not line.startswith("#")]


def contig_lines(contigs):
    return "".join(f"##contig=<ID={name},length={length}>\n" for name, length in contigs.items())


def run(*command):
    """Run a program. Its messages go to those of this program."""
    subprocess.run([*map(str, command)], check=True, stdout=sys.stderr)


def genotype(groups, contigs, options, haploid):
    """Ask kanpig for the genotype of each group whose call has a sequence that is not too long. It gives the others no genotype."""
    asked = {group.id: group for group in groups if group.best.has_sequence and group.best.length <= options["max_genotyped_length"]}
    if not asked:
        return  # kanpig fails if it gets no call that it can genotype.
    with open("ungenotyped.vcf", "w") as output:
        output.write("##fileformat=VCFv4.2\n" + contig_lines(contigs) + HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for name, group in asked.items():
            call = group.best
            output.write("\t".join([call.contig, str(call.position), name, call.ref, call.alt, ".", ".", f"SVTYPE={call.type};END={call.end}"]) + "\n")
    run("kanpig", "gt", "--input", "ungenotyped.vcf", "--reads", "alignment.bam", "--reference", "genome.fa", "--out", "genotyped.vcf",
        "--sample", options["sample"], "--threads", options["cores"], "--sizemin", options["min_sv_length"],
        "--sizemax", options["max_genotyped_length"], "--mapq", options["min_genotype_mapping_quality"], *haploid)
    for fields in records("genotyped.vcf"):
        values = dict(zip(fields[8].split(":"), fields[9].split(":")))
        group = asked.pop(fields[2])
        group.genotype = tuple(values[name] for name in GENOTYPE_FIELDS)
        alleles = set(re.split(r"[/|]", values["GT"]))
        if "1" in alleles:
            group.kanpig = "alternate"
        else:
            group.kanpig = "reference" if "0" in alleles else "no_answer"
    if asked:
        raise RuntimeError(f"kanpig left out {len(asked)} calls")


def ploidy(contigs):
    """The option for the regions with one copy, which only a sample with one chrX and one chrY has."""
    present = [name for name in ("chrX", "chrY") if name in contigs]
    if not present:
        return []
    with open("par.bed") as lines:
        both = [(name, int(start), int(end)) for name, start, end in (line.split("\t")[:3] for line in lines if line.strip())]
    for name in present:
        if not any(region[0] == name for region in both):
            raise Refused(f"par.bed has no region on {name}")
    with open("karyotype.json") as document:
        karyotype = json.load(document)
    if karyotype["schema_version"] != 1:
        raise Refused("karyotype.json has a schema version that this Task does not know")
    if karyotype["sex_chromosomes"] != "XY":
        return []
    with open("ploidy.bed", "w") as output:
        for name in present:
            position = 0
            for start, end in [*sorted(region[1:] for region in both if region[0] == name), (contigs[name], contigs[name])]:
                if start > position:
                    output.write(f"{name}\t{position}\t{start}\t1\n")
                position = max(position, end)
    return ["--ploidy-bed", "ploidy.bed"]


def duplicated_bases(group, genome, options):
    """The first and the last base of the reference of which an insertion is a second copy, or None.

    The inserted bases decide. If they are not similar enough, a call that says that it is a duplication does.
    """
    call = group.best
    if call.type != "INS":
        return None
    if call.has_sequence:
        inserted, before = call.alt[len(call.ref):], call.position + len(call.ref) - 1  # The bases of the reference in front of the insertion
        length = len(inserted)
        behind = bases_that_follow(inserted, before, length, genome, call.contig, options["min_sequence_similarity"])
        if behind is not None:
            return max(before + behind - length + 1, 1), min(before + behind, genome.get_reference_length(call.contig))
    called = [other for other in group.calls if other.supports and other.type == "DUP"]
    if called:
        call = min(called, key=lambda call: DESCRIBES.index(call.caller))
        return call.position + 1, call.end
    return None


def bases_that_follow(inserted, before, length, genome, contig, min_similarity):
    """How many bases of the original are behind an insertion that is a second copy of the bases around it. None if it is no such copy.

    The insertion can be at any place of the original. Then it starts with what follows there, and ends with what is in front of it.
    """
    most_errors = int((1 - min_similarity) * length)
    forward = reach(inserted, allowed(genome.fetch(contig, before, before + length + most_errors)), most_errors)
    backward = reach(inserted[::-1], allowed(genome.fetch(contig, max(before - length - most_errors, 0), before))[::-1], most_errors)
    for errors in range(most_errors + 1):
        for ahead in range(errors + 1):
            if forward[ahead] + backward[errors - ahead] >= length:
                return forward[ahead]
    return None


def reach(bases, reference, most_errors):
    """How many of the first bases fit to the start of the reference, with no error, with at most one, and so on. An error is another base, a missing one, or one too many."""
    reached, found = {}, []
    for errors in range(most_errors + 1):
        now = {}
        for shift in range(-errors, errors + 1):  # By how many bases the reference is ahead
            place = max(reached.get(shift, -1) + 1, reached.get(shift - 1, -1), reached.get(shift + 1, -1) + 1, 0)
            while place < len(bases) and 0 <= place + shift < len(reference) and bases[place] == reference[place + shift]:
                place += 1
            now[shift] = min(place, len(bases))
        reached = now
        found.append(max(reached.values()))
    return found


def consensus_line(group, duplicated):
    call = group.best
    supporting = [other for other in group.calls if other.supports]
    info = {"SVTYPE": call.type}
    if call.length:
        info |= {"SVLEN": -call.length if call.type == "DEL" else call.length, "END": call.end}
    if duplicated:
        info["DUPLICATED"] = f"{duplicated[0]},{duplicated[1]}"
    names = {caller: [other.id for other in supporting if other.caller == caller] for caller in CALLERS}
    info |= {caller.upper(): ",".join(ids) for caller, ids in names.items() if ids}
    info["ERROR_MODES"] = ",".join(dict.fromkeys(ERROR_MODES[caller] for caller in CALLERS if names[caller]))
    info["CALLED_AS"] = ",".join(dict.fromkeys(other.type for other in supporting))
    if rejected := [f"{other.caller}:{other.id}" for other in group.calls if not other.supports]:
        info["REJECTED"] = ",".join(rejected)
    if silent := [caller for caller in CALLERS if call.kind not in CAN_CALL[caller] and not names[caller]]:
        info["CANNOT_CALL"] = ",".join(silent)
    info["KANPIG"] = group.kanpig
    return "\t".join([call.contig, str(call.position), group.id, call.ref, call.alt, ".", ".", ";".join(f"{key}={value}" for key, value in info.items()),
                      ":".join(GENOTYPE_FIELDS), ":".join(group.genotype)]) + "\n"


def status_of(call, group):
    """What became of a raw call."""
    if not call.supports:
        return "rejected_by_caller"
    return "supports" if group.best else "too_short"


def main():
    options = json.loads(sys.argv[1])
    with open("alignment.bam", "rb") as alignment:
        alignment.seek(-28, 2)
        if alignment.read() != bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000"):
            raise Refused("The alignment is incomplete: it has no end marker")
    genome = pysam.FastaFile("genome.fa")
    contigs = dict(zip(genome.references, genome.lengths))
    haploid = ploidy(contigs)
    order = {name: number for number, name in enumerate(contigs)}
    calls = [call for caller in CALLERS for call in read_calls(caller, options["sample"], order, genome)]

    alleles = [call for call in calls if call.type in ("DEL", "INS", "DUP") and call.length]
    junctions = [call for call in calls if call.type == "INV" and call.length or BREAKEND.fullmatch(call.alt)]
    compared = {call.key for call in alleles + junctions}
    alone = [[call] for call in calls if call.key not in compared]  # Truvari has nothing to compare for them.
    groups = [Group(calls) for calls in (*compare(alleles, contigs, options, "alleles"), *compare(junctions, contigs, options, "junctions"), *alone)]
    number_of = {call.key: number for number, call in enumerate(calls)}
    for group in groups:
        group.calls.sort(key=lambda call: number_of[call.key])
        group.choose_best(options["min_sv_length"])
    consensus = sorted((group for group in groups if group.best), key=lambda group: (
        group.best.place, group.best.type, group.best.length or 0, group.best.alt))
    for number, group in enumerate(consensus, start=1):
        group.id = f"sv{number}"
    genotype(consensus, contigs, options, haploid)

    with open("consensus.vcf", "w") as output:
        output.write("##fileformat=VCFv4.2\n" + contig_lines(contigs) + HEADER)
        output.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", options["sample"]]) + "\n")
        output.writelines(consensus_line(group, duplicated_bases(group, genome, options)) for group in consensus)
    group_of = {call.key: group for group in groups for call in group.calls}
    with open("raw_calls.tsv", "w") as output:
        output.write("caller\tid\tcontig\tposition\ttype\tlength\tfilter\tgenotype\tconsensus\tstatus\n")
        for call in calls:
            group = group_of[call.key]
            output.write("\t".join([call.caller, call.id, call.raw_contig, str(call.raw_position), call.type, str(call.length or "."),
                                    call.filter, call.genotype, group.id, status_of(call, group)]) + "\n")


if __name__ == "__main__":
    try:
        main()
    except Refused as reason:
        print(reason, file=sys.stderr)
        sys.exit(REFUSED)
