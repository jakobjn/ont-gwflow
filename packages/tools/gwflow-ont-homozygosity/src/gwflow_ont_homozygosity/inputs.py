from collections.abc import Mapping

from gwflow_ont_module_result import Locus

# chrY is never there twice, apart from the regions that it shares with chrX.
JUDGED = [*(f"chr{number}" for number in range(1, 23)), "chrX"]


def homozygosity_loci(contigs: Mapping[str, int]) -> list[Locus]:
    """The loci of this module: each chromosome of a reference that can have two copies. `contigs` holds the length of each contig."""
    return [Locus(name, f"Long stretches of {name} in which both copies are the same", regions=[(name, 0, contigs[name])], decides=()) for name in JUDGED if name in contigs]
