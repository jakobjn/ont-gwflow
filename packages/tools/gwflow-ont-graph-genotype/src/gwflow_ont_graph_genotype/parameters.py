from dataclasses import dataclass


def _positive(record, *names):
    for name in names:
        if type(getattr(record, name)) is not int or getattr(record, name) < 1:
            raise ValueError(f"{name} must be a positive integer")


@dataclass(frozen=True)
class WindowParameters:
    """How many regions are examined, and which calls cannot be. The README explains each value.

    The parameters have no defaults, because they belong to the science profile of a pipeline.
    """

    max_regions: int
    max_allele_length: int
    min_homopolymer_length: int

    def __post_init__(self):
        _positive(self, "max_allele_length", "min_homopolymer_length")
        if type(self.max_regions) is not int or self.max_regions < 0:
            raise ValueError("max_regions must be an integer from 0")


@dataclass(frozen=True)
class GenotypeParameters:
    """When the graph gives an answer. The README explains each value.

    The parameters have no defaults, because they belong to the science profile of a pipeline.
    """

    min_genotype_quality: int
    min_reads: int
    max_window_reads: int
    min_sequence_similarity: float
    min_homopolymer_length: int

    def __post_init__(self):
        _positive(self, "min_genotype_quality", "min_reads", "max_window_reads", "min_homopolymer_length")
        if type(self.min_sequence_similarity) not in (int, float) or not 0 < self.min_sequence_similarity <= 1:
            raise ValueError("min_sequence_similarity must be a number above 0, and at most 1")
