"""Run Spectre on chr1 to chr22, and write its calls as a document. The Task carries this text in its command.

Usage: call.py PARAMETERS, where PARAMETERS is a JSON object. It reads depth/, genome.fa, and small_variants.vcf.gz.

Spectre takes its thresholds from the depth where heterozygous variants show two copies, and stops with an error if there are none.
"""

import gzip
import json
import os
import subprocess
import sys
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path

AUTOSOMES = [f"chr{number}" for number in range(1, 23)]
HETEROZYGOUS = 0.42, 0.58  # Spectre's own limits for the share of reads with the variant.
GAPS, BLACKLIST = (files("spectre") / "data" / name for name in ("hg38_metadata.mdr", "hg38_blacklist_v1.0.bed"))
LEFT_OUT = "Spectre leaves out this place. The genome has a gap there, or many people have another number of copies."


def main():
    parameters = json.loads(sys.argv[1])
    lengths = {name: int(length) for name, length, *_ in map(str.split, Path("genome.fa.fai").read_text().splitlines()) if name in AUTOSOMES}
    reason = why_not(lengths)
    calls = []
    if reason:
        for name in ("spectre.vcf", "spectre.bed"):
            Path(name).touch()
    else:
        run(lengths, parameters)
        for line in Path("spectre.bed").read_text().splitlines():
            if line:
                chromosome, start, end, kind, _, copies = line.split("\t")
                calls.append({"chromosome": chromosome, "start": int(start), "end": int(end), "type": kind, "copies": float(copies)})
    regions = []
    for name, length in lengths.items():
        parts = [(0, length, reason)] if reason else judged(length, left_out(name, parameters["bin_size"]))
        regions += [{"chromosome": name, "start": start, "end": end, "expected_copies": 2, "reason": why} for start, end, why in parts]
    write("calls.json", {"schema_version": 1, "caller": "spectre", "regions": regions, "calls": calls})
    write("versions.json", {"spectre": version("ont-spectre")})


def left_out(chromosome, bin_size):
    """The bins that Spectre does not look at, as sorted places. It leaves out each bin that starts in a place of its two lists, whose ends it includes."""
    gaps = [line.split("\t")[1:4] for line in GAPS.read_text().splitlines() if line.startswith("NSPOS\t")]
    listed = [line.split("\t")[:3] for line in BLACKLIST.read_text().splitlines()]
    places = [(int(start), int(end)) for name, start, end in [*gaps, *listed] if name == chromosome]
    return sorted((-(-start // bin_size) * bin_size, (end // bin_size + 1) * bin_size) for start, end in places)


def judged(length, left_out):
    """The parts of a chromosome that Spectre judges, and those that it leaves out, with the reason."""
    parts, place = [], 0
    for start, end in left_out:
        start, end = max(start, place), min(end, length)
        if start < end:
            if place < start:
                parts.append((place, start, None))
            if parts and parts[-1][2]:
                start, *_ = parts.pop()
            parts.append((start, end, LEFT_OUT))
            place = end
    if place < length:
        parts.append((place, length, None))
    return parts


def why_not(lengths):
    """Why Spectre cannot run on these files, or None."""
    summary = dict(line.split("\t")[::3] for line in Path("depth/depth.mosdepth.summary.txt").read_text().splitlines())
    if not any(float(summary.get(name, 0)) for name in lengths):
        return "The alignment has no reads on chr1 to chr22."
    if not has_heterozygous_variant(lengths):
        return "No small variant shows where the sample has two copies."
    return None


def has_heterozygous_variant(chromosomes):
    with gzip.open("small_variants.vcf.gz", "rt") as variants:
        for line in variants:
            if line.startswith("#"):
                continue
            chromosome, *_, names, values = line.rstrip("\n").split("\t")
            sample = dict(zip(names.split(":"), values.split(":")))
            share = sample.get("AF", sample.get("VAF"))
            if share is None:
                raise SystemExit("small_variants.vcf.gz has no share of reads (AF or VAF) for each variant, which Spectre needs")
            # A place with several variants has several shares, which Spectre skips.
            if chromosome in chromosomes and "," not in share and share != "." and HETEROZYGOUS[0] < float(share) < HETEROZYGOUS[1]:
                return True
    return False


def run(chromosomes, parameters):
    command = ["spectre", "CNVCaller", "--bin-size", parameters["bin_size"], "--coverage", "depth", "--sample-id", "spectre", "--output-dir", "out",
               "--reference", "genome.fa", "--snv", "small_variants.vcf.gz", "--metadata", GAPS,
               "--blacklist", BLACKLIST, "--only-chr", ",".join(chromosomes), "--min-cnv-len", parameters["min_length"]]
    # Matplotlib, which Spectre loads, wants a directory to write to.
    subprocess.run([*map(str, command)], check=True, env=os.environ | {"MPLCONFIGDIR": str(Path.cwd())})
    Path("out/spectre.vcf").rename("spectre.vcf")
    Path("out/spectre_cnv.bed").rename("spectre.bed")


def write(path, document):
    Path(path).write_text(json.dumps(document, indent=2) + "\n")


if __name__ == "__main__":
    main()
