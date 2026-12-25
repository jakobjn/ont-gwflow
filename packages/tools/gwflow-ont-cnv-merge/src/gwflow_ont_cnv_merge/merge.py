"""Merge the documents of the read-depth callers into one callset. The Task carries this text in its command.

Usage: merge.py REQUEST, where REQUEST is a JSON object. It reads CALLER.json of each caller that ran, and genome.fa.fai.
"""

import json
import platform
import subprocess
import sys
from itertools import chain, groupby
from pathlib import Path

HEADER = """##fileformat=VCFv4.2
##source=gwflow-ont-cnv-merge
##ALT=<ID=DEL,Description="Fewer copies than expected">
##ALT=<ID=DUP,Description="More copies than expected">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="DEL or DUP">
##INFO=<ID=END,Number=1,Type=Integer,Description="Last position of any of the merged calls">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length, which is negative for a DEL">
##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="The positions are those of bins">
##INFO=<ID=ERROR_MODE,Number=1,Type=String,Description="The one kind of evidence behind the record, whatever its callers">
##INFO=<ID=CALLERS,Number=.,Type=String,Description="Names of the callers. They share one error mode, so this is not a number of votes">
"""


def main():
    request = json.loads(sys.argv[1])
    lengths = [line.split("\t")[:2] for line in Path("genome.fa.fai").read_text().splitlines()]
    order = [name for name, _ in lengths]
    regions, calls = [], []
    for caller in request["callers"]:
        document = json.loads(Path(f"{caller}.json").read_text())
        if document["caller"] != caller:
            raise SystemExit(f"The document of {caller} holds the calls of {document['caller']}")
        regions += [{"caller": caller} | region for region in document["regions"]]
        calls += [{"caller": caller} | call for call in document["calls"]]
    regions.sort(key=lambda region: (order.index(region["chromosome"]), region["start"]))

    cnvs = sorted(map(merged, clusters(calls, request["min_overlap"])), key=lambda cnv: (order.index(cnv["chromosome"]), cnv["start"], cnv["end"], cnv["type"]))
    not_assessed = [{"caller": caller, "reason": reason} for caller, reason in request["not_assessed"].items()]
    write("cnvs.json", {"schema_version": 1, "error_mode": "read_depth", "not_assessed": not_assessed, "regions": regions, "cnvs": cnvs})
    write_vcf(lengths, not_assessed, cnvs)
    htslib = subprocess.run(["bgzip", "--version"], check=True, text=True, capture_output=True).stdout.splitlines()[0].split()[-1]
    write("versions.json", {"python": platform.python_version(), "htslib": htslib})


def clusters(calls, min_overlap):
    """Groups of calls that are linked by overlap, directly or through another call. The type and the chromosome are the same."""
    def place(call):
        return call["chromosome"], call["type"]

    for _, neighbors in groupby(sorted(calls, key=lambda call: (*place(call), call["start"])), key=place):
        found = []
        for call in neighbors:
            linked = [group for group in found if any(overlap(call, other) >= min_overlap for other in group)]
            found = [group for group in found if group not in linked]
            found.append([*chain.from_iterable(linked), call])
        yield from found


def overlap(one, other):
    """The share of the shorter call that both cover."""
    shared = min(one["end"], other["end"]) - max(one["start"], other["start"])
    return shared / min(call["end"] - call["start"] for call in (one, other))


def merged(calls):
    chromosome, kind = calls[0]["chromosome"], calls[0]["type"]
    start, end = min(call["start"] for call in calls), max(call["end"] for call in calls)
    calls = sorted(calls, key=lambda call: (call["caller"], call["start"]))
    return {
        "id": f"depth_{kind}_{chromosome}_{start}_{end}", "chromosome": chromosome, "start": start, "end": end, "type": kind,
        "callers": sorted({call["caller"] for call in calls}),
        "calls": [{field: call[field] for field in ("caller", "start", "end", "copies")} for call in calls],
    }


def write_vcf(lengths, not_assessed, cnvs):
    lines = [HEADER, *(f"##contig=<ID={name},length={length}>\n" for name, length in lengths)]
    for entry in not_assessed:
        reason = entry["reason"].replace("\\", "\\\\").replace('"', '\\"')
        lines.append(f'##not_assessed=<ID={entry["caller"]},Description="{reason}">\n')
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for cnv in cnvs:
        # The position of a symbolic allele is the base before it. The first base of a chromosome has none.
        position = max(cnv["start"], 1)
        length = cnv["end"] - position
        info = ";".join([f"SVTYPE={cnv['type']}", f"END={cnv['end']}", f"SVLEN={-length if cnv['type'] == 'DEL' else length}", "IMPRECISE",
                         "ERROR_MODE=read_depth", f"CALLERS={','.join(cnv['callers'])}"])
        lines.append(f"{cnv['chromosome']}\t{position}\t{cnv['id']}\tN\t<{cnv['type']}>\t.\t.\t{info}\n")
    Path("cnvs.vcf").write_text("".join(lines))
    subprocess.run(["bgzip", "cnvs.vcf"], check=True)
    subprocess.run(["tabix", "-p", "vcf", "cnvs.vcf.gz"], check=True)


def write(path, document):
    Path(path).write_text(json.dumps(document, indent=2) + "\n")


if __name__ == "__main__":
    main()
