from dataclasses import dataclass, fields
from pathlib import Path

from gwflow_ont_module_result import Locus


@dataclass(frozen=True)
class Pangenome:
    """The variants of a pangenome graph on GRCh38, that genome with its index, and the k-mer counts of `kmer_counts`.

    The VCF must be compressed with bgzip, have phased genotypes, and have no overlapping variants, as after `vcfbub -l 0`.
    """

    vcf: object
    fasta: object
    fai: object
    counts: object


@dataclass(frozen=True)
class Panel:
    """What Locityper needs to genotype a sample: the genome with its index, the k-mer counts of `kmer_counts`, and the database of `locus_database`."""

    fasta: object
    fai: object
    counts: object
    database: object

    def __post_init__(self):
        if missing := [field.name for field in fields(self) if not getattr(self, field.name)]:
            raise ValueError(f"The panel needs {', '.join(missing)}")


def panel_loci(bed: str | Path) -> list[Locus]:
    """The loci of a panel, from the BED file that `locus_database` read. This reads the file now, because a plan needs the names."""
    loci = []
    for line in Path(bed).read_text().splitlines():
        if line and not line.startswith("#"):
            chromosome, start, end, name = line.split("\t")[:4]
            loci.append(Locus(name, f"{name}: the haplotypes of the pangenome that fit best", regions=[(chromosome, int(start), int(end))], decides=()))
    if not loci:
        raise ValueError(f"{bed} has no loci")
    return loci
