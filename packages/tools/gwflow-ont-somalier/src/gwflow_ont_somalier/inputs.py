from dataclasses import dataclass


@dataclass(frozen=True)
class IdentitySites:
    """Common SNPs that tell people apart, as a compressed VCF with `AF` in INFO, and the reference FASTA with its index."""

    vcf: object
    fasta: object
    fai: object

    def __post_init__(self):
        if not all((self.vcf, self.fasta, self.fai)):
            raise ValueError("IdentitySites needs a VCF, a FASTA file, and its index")
