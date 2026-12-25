from dataclasses import dataclass


@dataclass(frozen=True)
class Reference:
    """The uncompressed FASTA file that the sample was aligned to, its samtools index, and a pangenome graph of minigraph with the same reference.

    The graph is in rGFA format, and can be compressed with gzip. Each is a path or a Retained output.
    """

    fasta: object
    fai: object
    graph: object

    def __post_init__(self):
        if not self.fasta or not self.fai or not self.graph:
            raise ValueError("Reference needs a FASTA file, its index, and a graph")
