from dataclasses import dataclass


@dataclass(frozen=True)
class Pangenome:
    """The variants of a pangenome graph on GRCh38, that genome with its index, and the k-mer counts of `kmer_counts`.

    The VCF must be compressed with bgzip, have phased genotypes, and have no overlapping variants, as after `vcfbub -l 0`.
    """

    vcf: object
    fasta: object
    fai: object
    counts: object
