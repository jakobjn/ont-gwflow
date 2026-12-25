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
    regions = [{"chromosome": name, "start": 0, "end": length, "expected_copies": 2, "reason": reason} for name, length in lengths.items()]
    write("calls.json", {"schema_version": 1, "caller": "spectre", "regions": regions, "calls": calls})
    write("versions.json", {"spectre": version("ont-spectre")})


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
    data = files("spectre") / "data"
    command = ["spectre", "CNVCaller", "--bin-size", parameters["bin_size"], "--coverage", "depth", "--sample-id", "spectre", "--output-dir", "out",
               "--reference", "genome.fa", "--snv", "small_variants.vcf.gz", "--metadata", data / "hg38_metadata.mdr",
               "--blacklist", data / "hg38_blacklist_v1.0.bed", "--only-chr", ",".join(chromosomes), "--min-cnv-len", parameters["min_length"]]
    # Matplotlib, which Spectre loads, wants a directory to write to.
    subprocess.run([*map(str, command)], check=True, stdout=sys.stderr, env=os.environ | {"MPLCONFIGDIR": str(Path.cwd())})
    Path("out/spectre.vcf").rename("spectre.vcf")
    Path("out/spectre_cnv.bed").rename("spectre.bed")


def write(path, document):
    Path(path).write_text(json.dumps(document, indent=2) + "\n")


if __name__ == "__main__":
    main()
