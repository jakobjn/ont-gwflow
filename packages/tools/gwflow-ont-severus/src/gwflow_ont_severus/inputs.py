from collections.abc import Mapping

from gwflow_ont_module_result import Locus

MAIN = [f"chr{name}" for name in (*range(1, 23), "X", "Y")]
KINDS = {
    "inversions": "Inversions: pieces of a chromosome that are turned around",
    "translocations": "Translocations: pieces of two chromosomes that are joined",
    "complex": "Complex rearrangements: several changes that belong together, among them inversions and translocations",
}


def rearrangement_loci(contigs: Mapping[str, int]) -> list[Locus]:
    """The loci of this module: three kinds of rearrangements, in all main chromosomes. `contigs` holds the length of each contig of the reference."""
    regions = [(name, 0, contigs[name]) for name in MAIN if name in contigs]
    if not regions:
        raise ValueError("The reference has none of the chromosomes chr1 to chr22, chrX, and chrY")
    # They are whole chromosomes, so the module only adds what it finds to the calls there.
    return [Locus(name, title, regions=regions, decides=()) for name, title in KINDS.items()]
