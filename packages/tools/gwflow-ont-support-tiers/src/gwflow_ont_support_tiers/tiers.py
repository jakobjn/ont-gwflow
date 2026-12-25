"""Mark how well each variant of the merged callset is supported, and add the copy-number variants.

It runs in the image, in the directory with its files: merged.vcf.gz, mosaic.vcf.gz, and cnvs.json. The argument is a JSON document.
It writes backbone.vcf.gz, mosaic_tiers.vcf.gz, and unresolved.bed.gz.
"""

import gzip
import heapq
import json
import subprocess
import sys
from collections import Counter
from contextlib import contextmanager
from itertools import groupby

# What the consensus of the structural variants calls the evidence of longcallD. The parameters give the one of DeepVariant.
LONGCALLD_ERROR_MODE = "phased_consensus"
UNSURE = "conflict", "not_compared"  # Values of MERGE that never pass
END_MARKER = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")  # The empty last block of a file of bgzip
REFUSED = 3  # The exit status for a reason that names no person and no variant, so the job log can have it

HEADER = """##FILTER=<ID=check,Description="A person must look at it: there is only one independent kind of evidence, or the callers contradict each other">
##INFO=<ID=ERROR_MODES,Number=.,Type=String,Description="The independent kinds of evidence. Callers with the same one make the same mistakes">
##INFO=<ID=DEPTH,Number=1,Type=String,Description="What the read depth says about a deletion or a duplication: changed (it has the same change, so it is evidence), other_change (a change that does not fit), no_change, too_short, or not_judged. The last two say nothing">
##INFO=<ID=SAME_EVENT,Number=.,Type=String,Description="The records of the same event, found in another way">
##INFO=<ID=COPIES,Number=.,Type=String,Description="Copies that each caller of copy-number variants estimates, as CALLER:COPIES">
"""
UNRESOLVED = "contig", "start", "end", "region", "reason", "records", "callers", "other"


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
    depth = Depth(callset, options)
    for fields in records("merged"):
        depth.look_at(fields)

    cnvs = sorted((cnv_record(cnv, depth) for cnv in callset["cnvs"]), key=lambda fields: place(fields, contigs))
    counts = Counter()
    write_backbone(heapq.merge((judge(fields, depth) for fields in records("merged", counts)), cnvs, key=lambda fields: place(fields, contigs)), counts)
    if counts["read"] + len(cnvs) != counts["written"]:
        raise Refused("The numbers do not add up: the result has another number of records than the callsets")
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

    def __init__(self, callset, options):
        self.options = options
        self.cnvs, self.judged = {}, {}
        for cnv in callset["cnvs"]:
            self.cnvs.setdefault(cnv["chromosome"], []).append(cnv)
        for region in callset["regions"]:
            if region["reason"] is None:
                self.judged.setdefault(region["chromosome"], []).append(region)
        self.says = {}  # What it says about a structural variant, and the IDs of the copy-number variants that are the same event, by ID
        self.partners = {}  # The structural variants that are the same event as a copy-number variant, by its ID

    def look_at(self, fields):
        info = info_of(fields)
        if info.get("SVTYPE") not in ("DEL", "DUP"):
            return
        start = int(fields[1])  # The first base after the position, counted from 0
        end = start + abs(int(info["SVLEN"]))
        near = [cnv for cnv in self.cnvs.get(fields[0], []) if shared(cnv, start, end)]
        same = self.same_event(near, info["SVTYPE"], start, end)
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
            modes = error_modes(info, self.options["deepvariant_error_mode"])
            self.partners.setdefault(cnv["id"], []).append((fields[2], modes, info["MERGE"] not in UNSURE))

    def same_event(self, near, kind, start, end):
        """The copy-number variants with most of their bases in the variant, if they have most of its bases together. Several can be pieces of a long one."""
        share = self.options["min_depth_overlap"]
        pieces = [cnv for cnv in near if cnv["type"] == kind and shared(cnv, start, end) >= share * (cnv["end"] - cnv["start"])]
        return pieces if sum(shared(cnv, start, end) for cnv in pieces) >= share * (end - start) else []


def judge(fields, depth):
    """The record with its tier in the filter."""
    info = info_of(fields)
    modes = error_modes(info, depth.options["deepvariant_error_mode"])
    if fields[2] in depth.says:
        info["DEPTH"], same = depth.says[fields[2]]
        if same:
            modes.append("read_depth")
            info["SAME_EVENT"] = ",".join(same)
    info["ERROR_MODES"] = ",".join(modes)
    return marked(fields, "PASS" if len(modes) > 1 and info["MERGE"] not in UNSURE else "check", info)


def error_modes(info, deepvariant):
    """The kinds of evidence behind a record. The consensus has already given those of the callers of structural variants."""
    modes = info["ERROR_MODES"].split(",") if "ERROR_MODES" in info else []
    modes += [{"deepvariant": deepvariant, "longcalld": LONGCALLD_ERROR_MODE}[caller] for caller in info["CALLERS"].split(",")
              if caller in ("deepvariant", "longcalld")]
    if not modes:
        raise Refused("A record of the merged callset has no kind of evidence")
    return list(dict.fromkeys(modes))


def cnv_record(cnv, depth):
    """A copy-number variant. It has the evidence of the structural variants that are the same event, as they have its own."""
    partners = depth.partners.get(cnv["id"], [])
    modes = dict.fromkeys(["read_depth", *(mode for _, modes, _ in partners for mode in modes)])
    # The position of a symbolic allele is the base before it. The first base of a chromosome has none.
    position = max(cnv["start"], 1)
    length = cnv["end"] - position
    info = {"SVTYPE": cnv["type"], "END": cnv["end"], "SVLEN": -length if cnv["type"] == "DEL" else length, "CALLERS": ",".join(cnv["callers"]),
            "MERGE": "bypassed", "ERROR_MODES": ",".join(modes)}
    if partners:
        info["SAME_EVENT"] = ",".join(name for name, _, _ in partners)
    copies = [f"{call['caller']}:{call['copies']}" for call in cnv["calls"] if call["copies"] is not None]
    if copies:
        info["COPIES"] = ",".join(copies)
    tier = "PASS" if any(sure for _, _, sure in partners) else "check"
    return [cnv["chromosome"], str(position), cnv["id"], "N", f"<{cnv['type']}>", ".", tier, info_text(info), "GT", "./."]


def unresolved_lines(contig, unsure):
    """One line for each region with calls that do not pass. Calls that were compared together have one region."""
    regions = {}
    for fields in unsure:
        regions.setdefault(info_of(fields).get("REGION", fields[2]), []).append(fields)
    lines = []
    for region, found in regions.items():
        infos = [info_of(fields) for fields in found]
        start = min(int(fields[1]) - 1 for fields in found)
        end = max(end_of(fields, info) for fields, info in zip(found, infos))
        reason = infos[0]["MERGE"] if infos[0]["MERGE"] in (*UNSURE, "one_caller") else "one_error_mode"
        callers = dict.fromkeys(caller for info in infos for caller in info["CALLERS"].split(","))
        other = dict.fromkeys(call for info in infos if "OTHER" in info for call in info["OTHER"].split(","))
        lines.append((start, end, region, reason, ",".join(fields[2] for fields in found), ",".join(callers), ",".join(other) or "."))
    return ["\t".join([contig, *map(str, values)]) + "\n" for values in sorted(lines)]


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
