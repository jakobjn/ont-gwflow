from dataclasses import dataclass


@dataclass(frozen=True)
class ConsensusParameters:
    """How similar two calls of one event are, and which calls kanpig genotypes. The README names the option behind each value.

    They have no defaults, because they belong to the science profile of a pipeline.
    """

    min_sv_length: int
    max_distance: int
    min_sequence_similarity: float
    min_size_similarity: float
    max_breakend_distance: int
    max_genotyped_length: int
    min_genotype_mapping_quality: int

    def __post_init__(self):
        for name in ("min_sv_length", "max_genotyped_length"):
            if type(getattr(self, name)) is not int or getattr(self, name) < 1:
                raise ValueError(f"{name} must be a positive integer")
        for name in ("max_distance", "max_breakend_distance", "min_genotype_mapping_quality"):
            if type(getattr(self, name)) is not int or getattr(self, name) < 0:
                raise ValueError(f"{name} must be a whole number, and not negative")
        for name in ("min_sequence_similarity", "min_size_similarity"):
            if type(getattr(self, name)) not in (int, float) or not 0 < getattr(self, name) <= 1:
                raise ValueError(f"{name} must be a number above 0, and at most 1")
        if self.max_genotyped_length < self.min_sv_length:
            raise ValueError("max_genotyped_length must not be below min_sv_length")
