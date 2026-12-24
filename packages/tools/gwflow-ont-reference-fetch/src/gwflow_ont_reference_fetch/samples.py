"""List the samples in graphs and variant files, and fail if a file holds a sample that is not expected."""

import gzip
import json
import platform
import sys
from pathlib import Path


def lines(path):
    with path.open("rb") as file:
        compressed = file.read(2) == b"\x1f\x8b"
    with (gzip.open if compressed else open)(path, "rt") as file:
        yield from file


def gfa_paths(path):
    """The sample and contig in the SN tag of every segment, such as HG00097#1#CM094060.1."""
    for line in lines(path):
        if line.startswith("S\t"):
            _, segment, _, *tags = line.rstrip("\n").split("\t")
            name = next((tag[5:] for tag in tags if tag.startswith("SN:Z:")), None)
            if name is None:
                raise ValueError(f"has the segment {segment} without an SN tag")
            yield name.partition("#")[0], name.rpartition("#")[2]


def vcf_paths(path):
    for line in lines(path):
        if line.startswith("#CHROM"):
            yield from ((sample, None) for sample in line.rstrip("\n").split("\t")[9:])
        if not line.startswith("##"):
            return


def table_paths(path):
    for line in lines(path):
        yield line.rstrip("\n").split("\t")


FORMATS = {"gfa": gfa_paths, "vcf": vcf_paths, "table": table_paths}


def main(formats, expected, excluded_contigs):
    samples, problems = {}, []
    for name, kind in formats.items():
        try:
            paths = {tuple(path) for path in FORMATS[kind](Path("files", name))}
        except ValueError as error:
            problems.append(f"{name} {error}")
            continue
        samples[name] = sorted({sample for sample, _ in paths})
        if not paths:
            problems.append(f"{name} names no sample")
        problems += [f"{name} holds {sample}, which is not in the list of its samples"
                     for sample in samples[name] if sample not in expected]
        problems += [f"{name} holds {contig}, which comes from a benchmark sample"
                     for contig in excluded_contigs if tuple(contig.split("#")) in paths]
    if problems:
        sys.exit("\n".join(problems))
    Path("samples.json").write_text(json.dumps(samples, indent=2) + "\n")
    Path("versions.json").write_text(json.dumps({"python": platform.python_version()}) + "\n")


main(*map(json.loads, sys.argv[1:]))
