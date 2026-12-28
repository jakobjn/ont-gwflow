"""Write the graph of each chromosome as a file of its own, which has the same nodes and haplotypes.

A chromosome absent from the reference or graph gets a NO_GRAPH marker.
"""

import glob
import os
from pathlib import Path


def main(chromosomes, cores):
    contigs = {line.split("\t")[0] for line in Path("genome.fa.fai").read_text().splitlines()}
    parts = split(contigs.intersection(chromosomes), cores)
    for chromosome in chromosomes:
        destination = Path(f"graph.{chromosome}.gbz")
        if chromosome in parts:
            os.replace(parts[chromosome], destination)
        else:
            destination.write_bytes(NO_GRAPH)


def split(chromosomes, cores):
    """The file of each chromosome that the graph has.

    `vg chunk` writes a file for each part of the graph that is not joined to the others. Its name has only one of the contigs in it, and that can be
    one of another reference, such as CHM13. So the paths of GRCh38 in the file count, and not its name.
    """
    known = reference_contigs("graph.gbz") & {*chromosomes}
    if not known:
        raise Refused("The graph has none of the chromosomes of the reference")
    subprocess.run(["vg", "chunk", "--threads", str(cores), "--xg-name", "graph.gbz", "--gbz", "--prefix", "part"], check=True)
    parts = {}
    for path in glob.glob("part_*.gbz"):
        contigs = reference_contigs(path) & known
        if len(contigs) > 1:
            raise Refused(f"The graph has {' and '.join(sorted(contigs))} in one part")
        for contig in contigs:
            if contig in parts:
                raise Refused(f"The graph has {contig} in several parts that are not joined")
            parts[contig] = path
    if parts.keys() != known:
        raise Refused(f"The graph was split without {' and '.join(sorted(known - parts.keys()))}")
    return parts


def reference_contigs(path):
    """The contigs of GRCh38 in a graph. A path is named GRCh38#0#chr1, or GRCh38#0#chr1[5000] if it starts at that base."""
    names = subprocess.run(["vg", "paths", "--list", "--sample", "GRCh38", "--xg", path], check=True, text=True, stdout=subprocess.PIPE).stdout
    return {name.split("#")[-1].partition("[")[0] for name in names.splitlines()}


start(main)
