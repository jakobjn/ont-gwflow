"""Mark how well each variant of the merged callset is supported, and add the copy-number variants.

It runs in the image, in the directory with its files: merged.vcf.gz, mosaic.vcf.gz, and cnvs.json. A second run also has answers.tsv, which says what
the pangenome graph has to say about the calls that did not pass in the first run. The argument is a JSON document.
It writes backbone.vcf.gz, mosaic_tiers.vcf.gz, and unresolved.bed.gz.
"""

import csv
import gzip
import heapq
import json
import re
import subprocess
import sys
from collections import Counter
from contextlib import contextmanager
from itertools import groupby

# What the consensus of the structural variants calls the evidence of longcallD. The parameters give the one of DeepVariant.
LONGCALLD_ERROR_MODE = "phased_consensus"
UNSURE = "conflict", "not_compared"  # Values of MERGE that only pass if the graph settles them
END_MARKER = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")  # The empty last block of a file of bgzip
OTHER_CALLS = "The answers of the graph are not about the calls that do not pass"
REFUSED = 3  # The exit status for a reason that names no person and no variant, so the job log can have it

HEADER = """##FILTER=<ID=check,Description="A person must look at it: there is only one independent kind of evidence, or the callers contradict each other">
##INFO=<ID=ERROR_MODES,Number=.,Type=String,Description="The independent kinds of evidence. Callers with the same one make the same mistakes">
##INFO=<ID=DEPTH,Number=1,Type=String,Description="What the read depth says about a deletion or a duplication: changed (it has the same change, so it is evidence), other_change (a change that does not fit), no_change, too_short, or not_judged. The last two say nothing">
##INFO=<ID=SAME_EVENT,Number=.,Type=String,Description="The records of the same event, found in another way">
##INFO=<ID=COPIES,Number=.,Type=String,Description="Copies that each caller of copy-number variants estimates, as CALLER:COPIES">
##INFO=<ID=GRAPH,Number=1,Type=String,Description="What the reads say on the pangenome graph: supports, other_copies (the variant is there, but on another number of copies than its callers say), or other_allele (it is on no copy). Any other value is the reason why the graph says nothing">
##INFO=<ID=GRAPH_COPIES,Number=1,Type=Integer,Description="Copies with the variant, by the pangenome graph">
##INFO=<ID=GENOTYPE_BEFORE,Number=1,Type=String,Description="The genotype of the callers, where the number of copies by the pangenome graph has replaced it">
"""
UNRESOLVED = "contig", "start", "end", "region", "reason", "records", "callers", "other", "graph", "local_assembly"


class Refused(Exception):
    pass


def main():
    options = json.loads(sys.argv[1])
    contigs = read_contigs("merged", options["sample"])
    read_contigs("mosaic", options["sample"])
    with open("cnvs.json") as document:
        callset = json.load(document)
    if callset["schema_version"] != 1:
        raise Refused("The copy-number callset has a schema version that this Task does not know")
    if not {cnv["chromosome"] for cnv in callset["cnvs"]} <= set(contigs):
        raise Refused("The copy-number callset has a contig that the merged callset does not have")
    graph = Graph(options)
    if graph.answers:
        for fields in records("merged"):
            graph.look_at(fields)
        graph.settle()
    depth = Depth(callset, options, graph)
    for fields in records("merged"):
        depth.look_at(fields)

    cnvs = sorted((cnv_record(cnv, depth, graph) for cnv in callset["cnvs"]), key=lambda fields: place(fields, contigs))
    counts = Counter()
    write_backbone(heapq.merge((judge(fields, depth, graph) for fields in records("merged", counts)), cnvs, key=lambda fields: place(fields, contigs)), counts)
    if counts["read"] + len(cnvs) != counts["written"]:
        raise Refused("The numbers do not add up: the result has another number of records than the callsets")
    if graph.answers is not None and graph.used != len(graph.answers):
        raise Refused(OTHER_CALLS)
    write_mosaic(options["deepvariant_error_mode"])


def write_backbone(judged, counts):
    with compressed("backbone.vcf.gz") as backbone, compressed("unresolved.bed.gz") as unresolved:
        backbone.writelines(header("merged"))
        unresolved.write("#" + "\t".join(UNRESOLVED) + "\n")
        for contig, found in groupby(judged, key=lambda fields: fields[0]):
            unsure = []
            for fields in found:
                backbone.write("\t".join(fields) + "\n")
                counts["written"] += 1
                if fields[6] == "check":
                    unsure.append(fields)
            unresolved.writelines(unresolved_lines(contig, unsure))


def write_mosaic(deepvariant_error_mode):
    with compressed("mosaic_tiers.vcf.gz") as mosaic:
        mosaic.writelines(header("mosaic"))
        for fields in records("mosaic"):
            info = info_of(fields)
            info["ERROR_MODES"] = ",".join(error_modes(info, deepvariant_error_mode))
            mosaic.write("\t".join(marked(fields, f"{fields[6]};check", info)) + "\n")


class Depth:
    """What the read depth says about each deletion and duplication."""

    def __init__(self, callset, options, graph):
        self.options, self.graph = options, graph
        self.cnvs, self.judged = {}, {}
        for cnv in callset["cnvs"]:
            self.cnvs.setdefault(cnv["chromosome"], []).append(cnv)
        for region in callset["regions"]:
            if region["reason"] is None:
                self.judged.setdefault(region["chromosome"], []).append(region)
        self.says = {}  # What it says about a structural variant, and the IDs of the copy-number variants that are the same event, by ID
        # The structural variants that are the same event as a copy-number variant, by its ID: the ID and the kinds of evidence of each, whether nothing
        # contradicts it, and whether that is so with the graph
        self.partners = {}

    def look_at(self, fields):
        info = info_of(fields)
        kind = info.get("SVTYPE")
        if "DUPLICATED" in info:  # An insertion that is a second copy of these bases
            first, end = map(int, info["DUPLICATED"].split(","))
            kind, start = "DUP", first - 1
        elif kind in ("DEL", "DUP"):
            start = int(fields[1])  # The first base after the position, counted from 0
            end = start + abs(int(info["SVLEN"]))
        else:
            return
        near = [cnv for cnv in self.cnvs.get(fields[0], []) if shared(cnv, start, end)]
        same = self.same_event(near, kind, start, end)
        if same:
            says = "changed"
        elif near:
            says = "other_change"
        elif end - start < self.options["min_depth_visible_length"]:
            says = "too_short"
        elif any(region["start"] <= start and end <= region["end"] for region in self.judged.get(fields[0], [])):
            says = "no_change"
        else:
            says = "not_judged"
        self.says[fields[2]] = says, [cnv["id"] for cnv in same]
        for cnv in same:
            modes = error_modes(info, self.options["deepvariant_error_mode"]) + self.graph.error_modes(fields[2])
            sure = info["MERGE"] not in UNSURE
            self.partners.setdefault(cnv["id"], []).append((fields[2], modes, sure, sure or fields[2] in self.graph.settled))

    def same_event(self, near, kind, start, end):
        """The copy-number variants with most of their bases in the variant, if they have most of its bases together. Several can be pieces of a long one."""
        share = self.options["min_depth_overlap"]
        pieces = [cnv for cnv in near if cnv["type"] == kind and shared(cnv, start, end) >= share * (cnv["end"] - cnv["start"])]
        return pieces if sum(shared(cnv, start, end) for cnv in pieces) >= share * (end - start) else []


class Graph:
    """What the pangenome graph says about the calls that do not pass without it.

    A call has its support if the reads have it on as many copies as one of its callers says.
    """

    def __init__(self, options):
        self.error_mode, self.answers = options["graph_error_mode"], None
        self.says = {}  # What the graph says about each call, by ID
        self.unsure = {}  # The calls of each region in conflict, as ID and INFO, by region
        self.settled = set()  # The calls of the side that is right, by ID
        self.used = 0  # The number of answers that were used
        if options["graph_answers"]:
            with open("answers.tsv", newline="") as lines:
                self.answers = {row["record"]: row for row in csv.DictReader(lines, delimiter="\t")}

    def look_at(self, fields):
        name, info = fields[2], info_of(fields)
        if name not in self.answers:
            return
        self.says[name] = self.verdict(name, info)
        if info["MERGE"] in UNSURE:
            self.unsure.setdefault(region_of(fields, info), []).append((name, info))

    def verdict(self, name, info):
        copies, ploidy = self.copies(name)
        if copies is None:
            return self.answers[name]["status"]
        if copies == 0:
            return "other_allele"
        stated = {number for number in stated_copies(info, ploidy).values() if number}
        return "supports" if not stated or copies in stated else "other_copies"

    def copies(self, name):
        """The number of copies with a call, and how many copies there are. Both are None if the graph says nothing."""
        answer = self.answers[name]
        return (int(answer["copies"]), int(answer["ploidy"])) if answer["status"] == "judged" else (None, None)

    def settle(self):
        """Find the conflicts in which the graph supports one side completely, and nothing of the other."""
        if self.error_mode == "none":
            return
        for calls in self.unsure.values():
            copies, ploidies = zip(*(self.copies(name) for name, _ in calls))
            if None in copies:
                continue
            stated = [stated_copies(info, ploidy) for (_, info), ploidy in zip(calls, ploidies)]
            callers = {caller for numbers in stated for caller in numbers}
            # A caller that does not have a call of the region says that it is on no copy.
            sides = [tuple(numbers.get(caller, 0) for numbers in stated) for caller in callers]
            # Callers with the same numbers can still disagree about which calls are on one copy. If they were never compared, nothing says so.
            compared = calls[0][1]["MERGE"] == "conflict"
            contradicted = any(None not in side and side != copies for side in sides)
            if copies in sides and (contradicted or not compared):
                self.settled |= {name for name, _ in calls if self.says[name] == "supports"}

    def error_modes(self, name):
        """The kind of evidence that the graph gives a call, as a list, which is empty if there is none."""
        return [self.error_mode] if self.error_mode != "none" and self.says.get(name) == "supports" else []

    def explain(self, name, info):
        """Write into a record that does not pass by itself what the graph says about it."""
        if self.answers is None:
            return
        if name not in self.answers:
            raise Refused(OTHER_CALLS)
        self.used += 1
        info["GRAPH"] = self.says.get(name, self.answers[name]["status"])
        copies, _ = self.copies(name)
        if copies is not None:
            info["GRAPH_COPIES"] = copies

    def genotype(self, fields, info):
        """The sample fields of a call that passes because of the graph. Another number of copies than that of the graph is replaced."""
        copies, ploidy = self.copies(fields[2])
        sample = dict(zip(fields[8].split(":"), fields[9].split(":")))
        before = sample["GT"]
        if copies_of(before, ploidy) == copies:
            return fields[9]
        info["GENOTYPE_BEFORE"] = before
        if copies == ploidy:
            sample["GT"] = "/".join("1" * ploidy)
        else:
            # A dot is an allele that nobody states.
            reference = any("0" in split_genotype(said) and copies_of(said, ploidy) == copies for _, said in statements(info))
            sample["GT"] = "0/1" if reference else "./1"
        # Both were about the genotype before.
        sample |= {key: "." for key in ("GQ", "PS") if key in sample}
        return ":".join(sample.values())


def statements(info):
    """What each caller says itself, as (caller, genotype). A caller with a filter does not call the variant."""
    said = [statement.split(":") for statement in info.get("GENOTYPES", "").split(",")]
    return [tuple(statement) for statement in said if len(statement) == 2]


def stated_copies(info, ploidy):
    """The number of copies that each caller states, by caller. It is None if it states none."""
    found = {}
    for caller, genotype in statements(info):
        found.setdefault(caller, []).append(copies_of(genotype, ploidy))
    # Several calls of one caller that are one event together are on every copy only if each of them is.
    return {caller: None if None in numbers else min(numbers) for caller, numbers in found.items()}


def copies_of(genotype, ploidy):
    """The number of copies with the variant. The genotype can be the caller's own, in which the variant has any number, and the other one too."""
    alleles = {*split_genotype(genotype)}
    if not alleles - {"0", "."}:
        return None if "." in alleles else 0
    return ploidy if len(alleles) == 1 else 1


def split_genotype(genotype):
    return re.split(r"[/|]", genotype)


def judge(fields, depth, graph):
    """The record with its tier in the filter."""
    name, info = fields[2], info_of(fields)
    modes = error_modes(info, depth.options["deepvariant_error_mode"])
    if name in depth.says:
        info["DEPTH"], same = depth.says[name]
        if same:
            modes.append("read_depth")
            info["SAME_EVENT"] = ",".join(same)
    sure = info["MERGE"] not in UNSURE
    passes = sure and len(modes) > 1
    if not passes:
        graph.explain(name, info)
        modes += graph.error_modes(name)
        passes = (sure or name in graph.settled) and len(modes) > 1
        if passes:
            fields = [*fields[:9], graph.genotype(fields, info)]
    info["ERROR_MODES"] = ",".join(modes)
    return marked(fields, "PASS" if passes else "check", info)


def error_modes(info, deepvariant):
    """The kinds of evidence behind a record. The consensus has already given those of the callers of structural variants."""
    modes = info["ERROR_MODES"].split(",") if "ERROR_MODES" in info else []
    modes += [{"deepvariant": deepvariant, "longcalld": LONGCALLD_ERROR_MODE}[caller] for caller in info["CALLERS"].split(",")
              if caller in ("deepvariant", "longcalld")]
    if not modes:
        raise Refused("A record of the merged callset has no kind of evidence")
    return list(dict.fromkeys(modes))


def cnv_record(cnv, depth, graph):
    """A copy-number variant. It has the evidence of the structural variants that are the same event, as they have its own."""
    partners = depth.partners.get(cnv["id"], [])
    modes = dict.fromkeys(["read_depth", *(mode for _, modes, _, _ in partners for mode in modes)])
    # The position of a symbolic allele is the base before it. The first base of a chromosome has none.
    position = max(cnv["start"], 1)
    length = cnv["end"] - position
    info = {"SVTYPE": cnv["type"], "END": cnv["end"], "SVLEN": -length if cnv["type"] == "DEL" else length, "CALLERS": ",".join(cnv["callers"]),
            "MERGE": "bypassed", "ERROR_MODES": ",".join(modes)}
    if partners:
        info["SAME_EVENT"] = ",".join(name for name, *_ in partners)
    copies = [f"{call['caller']}:{call['copies']}" for call in cnv["calls"] if call["copies"] is not None]
    if copies:
        info["COPIES"] = ",".join(copies)
    if not any(sure for _, _, sure, _ in partners):
        graph.explain(cnv["id"], info)
    tier = "PASS" if any(settled for *_, settled in partners) else "check"
    return [cnv["chromosome"], str(position), cnv["id"], "N", f"<{cnv['type']}>", ".", tier, info_text(info), "GT", "./."]


def unresolved_lines(contig, unsure):
    """One line for each region with calls that do not pass. Calls that were compared together have one region."""
    regions = {}
    for fields in unsure:
        regions.setdefault(region_of(fields, info_of(fields)), []).append(fields)
    lines = []
    for region, found in regions.items():
        infos = [info_of(fields) for fields in found]
        start = min(int(fields[1]) - 1 for fields in found)
        end = max(end_of(fields, info) for fields, info in zip(found, infos))
        reason = infos[0]["MERGE"] if infos[0]["MERGE"] in (*UNSURE, "one_caller") else "one_error_mode"
        callers = dict.fromkeys(caller for info in infos for caller in info["CALLERS"].split(","))
        other = dict.fromkeys(call for info in infos if "OTHER" in info for call in info["OTHER"].split(","))
        graph = ",".join(info.get("GRAPH", ".") for info in infos)
        lines.append((start, end, region, reason, ",".join(fields[2] for fields in found), ",".join(callers), ",".join(other) or ".", graph, "none"))
    return ["\t".join([contig, *map(str, values)]) + "\n" for values in sorted(lines)]


def region_of(fields, info):
    """The region of the calls that were compared together. A structural variant is one of its own."""
    return info.get("REGION", fields[2])


def end_of(fields, info):
    if fields[4].startswith("<"):
        return int(info["END"])
    return int(fields[1]) - 1 + len(fields[3])


def shared(cnv, start, end):
    """The number of bases that a copy-number variant has from start to end."""
    return max(0, min(cnv["end"], end) - max(cnv["start"], start))


def place(fields, contigs):
    return contigs[fields[0]], int(fields[1])


def read_contigs(name, sample):
    """The contigs of a complete callset, with their number."""
    with open(f"{name}.vcf.gz", "rb") as file:
        file.seek(-len(END_MARKER), 2)
        if file.read() != END_MARKER:
            raise Refused(f"The callset {name} is incomplete: it has no end marker")
    lines = vcf_header(name)
    if lines[-1].split("\t")[9:] != [f"{sample}\n"]:
        raise Refused(f"The callset {name} is not of this sample alone")
    names = [line.partition("=<ID=")[2].partition(",")[0] for line in lines if line.startswith("##contig=<ID=")]
    return {contig: number for number, contig in enumerate(names)}


def vcf_header(name):
    lines = []
    with gzip.open(f"{name}.vcf.gz", "rt") as file:
        for line in file:
            if not line.startswith("#"):
                break
            lines.append(line)
    return lines


def header(name):
    """The header of the input, with the fields of this step instead of their earlier definitions."""
    *lines, names = vcf_header(name)
    return [*(line for line in lines if f"{line.partition(',')[0]}," not in HEADER), HEADER, names]


def records(name, counts=None):
    with gzip.open(f"{name}.vcf.gz", "rt") as lines:
        for line in lines:
            if not line.startswith("#"):
                if counts is not None:
                    counts["read"] += 1
                yield line.rstrip("\n").split("\t")


def info_of(fields):
    return dict(field.partition("=")[::2] for field in fields[7].split(";"))


def info_text(info):
    return ";".join(f"{key}={value}" if value != "" else key for key, value in info.items())


def marked(fields, tier, info):
    return [*fields[:6], tier, info_text(info), *fields[8:]]


@contextmanager
def compressed(path):
    """Write text through bgzip."""
    with open(path, "wb") as output, subprocess.Popen(["bgzip", "--stdout"], stdin=subprocess.PIPE, stdout=output, text=True) as bgzip:
        yield bgzip.stdin
    if bgzip.returncode:
        raise RuntimeError(f"bgzip could not write {path}")


if __name__ == "__main__":
    try:
        main()
    except Refused as reason:
        print(reason, file=sys.stderr)
        sys.exit(REFUSED)
