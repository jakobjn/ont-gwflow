from collections.abc import Sequence
from dataclasses import dataclass


@dataclass(frozen=True)
class HomozygosityParameters:
    """What counts as a long stretch. There are no defaults, because these values belong to the science profile of a pipeline.

    A stretch has at least `min_length` bases, and ends where the next variant is more than `max_gap` bases away. The copies may differ in between, for at
    most `max_break` bases at a time. These bases do not count as part of its length. A chromosome with fewer than `min_snvs` usable variants is not
    assessed. `allele_frequency` is what BCFtools assumes for each variant, and `genotype_error` the Phred score of a wrong genotype. A stretch on one of
    the `imprinted_chromosomes` gets a note, because genes there depend on the parent that they come from.
    """

    min_length: int
    max_gap: int
    max_break: int
    min_snvs: int
    allele_frequency: float
    genotype_error: int
    imprinted_chromosomes: Sequence[str]

    def __post_init__(self):
        for name in ("min_length", "max_gap", "max_break", "min_snvs", "genotype_error"):
            if type(getattr(self, name)) is not int or getattr(self, name) < 1:
                raise ValueError(f"{name} must be a positive whole number")
        if type(self.allele_frequency) is not float or not 0 < self.allele_frequency < 1:
            raise ValueError("allele_frequency must be between 0 and 1")
        if isinstance(self.imprinted_chromosomes, str) or not all(isinstance(name, str) for name in self.imprinted_chromosomes):
            raise ValueError("imprinted_chromosomes must be a list of names")
