from dataclasses import dataclass


@dataclass(frozen=True)
class SamplingParameters:
    """How many haplotypes the personalized graph gets. It has no default, because it belongs to the science profile of a pipeline."""

    num_haplotypes: int

    def __post_init__(self):
        if type(self.num_haplotypes) is not int or self.num_haplotypes < 1:
            raise ValueError("num_haplotypes must be a positive integer")
