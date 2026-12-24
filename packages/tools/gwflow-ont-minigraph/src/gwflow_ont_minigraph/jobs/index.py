"""Print an SV graph with nodes of limited length, and list its segments and its reference contigs.

vg copies a whole node for every difference between a read and the graph, and segments can have millions of bases.
"""

import gzip
import sys
from collections import Counter


def lines(path):
    with open(path, "rb") as file:
        compressed = file.read(2) == b"\x1f\x8b"
    with (gzip.open if compressed else open)(path, "rb") as file:
        yield from file


prefix, node_length = sys.argv[1].encode(), int(sys.argv[2])
write = sys.stdout.buffer.write
segments, sizes, ends, nodes = {}, Counter(), Counter(), 0
with open("graph.segments.tsv", "wb") as table:
    table.write(b"node_length\t%d\n" % node_length)
    for line in lines("graph.gfa"):
        kind, *fields = line.rstrip(b"\n").split(b"\t")
        if kind == b"S":
            name, bases, *tags = fields
            tags = {tag[:2]: tag[5:] for tag in tags}
            if not tags.keys() >= {b"SN", b"SO", b"SR"}:
                sys.exit(f"Segment {name.decode()} has no SN, SO, and SR. The graph must be an rGFA file, as minigraph writes it.")
            contig, start, rank = tags[b"SN"], int(tags[b"SO"]), tags[b"SR"]
            if rank == b"0":
                contig = contig.removeprefix(prefix)
                sizes[contig] += len(bases)
                ends[contig] = max(ends[contig], start + len(bases))
            first = nodes + 1
            for offset in range(0, len(bases), node_length):
                nodes += 1
                write(b"S\t%d\t%b\tSN:Z:%b\tSO:i:%d\tSR:i:%b\n"
                      % (nodes, bases[offset:offset + node_length], contig, start + offset, rank))
                if offset:
                    write(b"L\t%d\t+\t%d\t+\t0M\n" % (nodes - 1, nodes))
            segments[name] = first, nodes
            table.write(b"%b\t%d\t%d\n" % (name, first, len(bases)))
        elif kind == b"L":
            name, strand, next_name, next_strand, overlap, *_ = fields
            if overlap not in (b"0M", b"*"):
                sys.exit(f"The segments {name.decode()} and {next_name.decode()} overlap, which this index does not support.")
            write(b"L\t%d\t%b\t%d\t%b\t0M\n" % (segments[name][strand == b"+"], strand,
                                                 segments[next_name][next_strand == b"-"], next_strand))

with open("genome.fa.fai", "rb") as file:
    reference = {contig: int(size) for contig, size, *_ in (line.split(b"\t") for line in file)}
problems = [f"{contig.decode()} has {sizes[contig]} bases up to position {ends[contig]} in the graph, and "
            f"{reference.get(contig, 'no entry')} in the reference"
            for contig in sizes if not sizes[contig] == ends[contig] == reference.get(contig)]
if problems or not sizes:
    sys.exit("\n  ".join([f"The reference contigs of the graph, without the prefix {prefix.decode()!r}, are not those of the reference:",
                          *(problems or ["the graph has none"])]))
with open("graph.contigs.tsv", "wb") as table:
    table.writelines(b"%b\t%d\n" % item for item in sizes.items())
