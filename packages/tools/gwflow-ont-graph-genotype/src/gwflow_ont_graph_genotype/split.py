"""Write the graph of each chromosome as a file of its own, which has the same nodes and haplotypes.

If the graph does not have a chromosome, its file has the text NO_GRAPH. If the sample has no call to examine, the graph is not split, and all files
are empty.
"""

import glob
import os
from pathlib import Path


def main(chromosomes):
    examine = any(window.status == EXAMINE for window in table("windows.tsv", Window))
    for chromosome in chromosomes:
        Path(f"graph.{chromosome}.gbz").write_bytes(NO_GRAPH if examine else b"")
    if examine:
        for chromosome, part in split(chromosomes).items():
            os.replace(part, f"graph.{chromosome}.gbz")


def split(chromosomes):
    """The file of each chromosome that the graph has.

    `vg chunk` writes a file for each part of the graph that is not joined to the others. Its name has only one of the contigs in it, and that can be
    one of another reference, such as CHM13. So the paths of GRCh38 in the file count, and not its name.
    """
    known = reference_contigs("graph.gbz") & {*chromosomes}
    if not known:
        raise Refused("The graph has none of the chromosomes of the reference")
    subprocess.run(["vg", "chunk", "--threads", "1", "--xg-name", "graph.gbz", "--gbz", "--prefix", "part"], check=True)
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
