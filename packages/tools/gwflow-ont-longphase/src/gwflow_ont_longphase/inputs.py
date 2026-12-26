from dataclasses import dataclass


@dataclass(frozen=True)
class Reference:
    """The uncompressed FASTA file that the sample was aligned to, and its samtools index. Each is a path or a Retained output."""

    fasta: object
    fai: object

    def __post_init__(self):
        if not self.fasta or not self.fai:
            raise ValueError("Reference needs a FASTA file and its index")


@dataclass(frozen=True)
class Annotation:
    """What is known about places of the reference. Each is a path or a Retained output.

    `genes` is a compressed GFF3 file with the genes of GENCODE. `par_regions` is a BED file with the pseudoautosomal regions, and is needed if the
    reference has chrX or chrY.
    """

    genes: object
    par_regions: object | None = None

    def __post_init__(self):
        if not self.genes:
            raise ValueError("Annotation needs the genes")
