from dataclasses import dataclass


@dataclass(frozen=True)
class PhaseParameters:
    """Which variants LongPhase gets. The README explains each value.

    `tiers` are the FILTER values of the variants that are phased. They have no defaults, because they belong to the science profile of a pipeline.
    """

    tiers: tuple[str, ...]
    max_sv_length: int
    use_methylation: bool

    def __post_init__(self):
        if not isinstance(self.tiers, (list, tuple)) or not self.tiers or not all(isinstance(tier, str) and tier for tier in self.tiers):
            raise ValueError("tiers must be a list of FILTER values")
        object.__setattr__(self, "tiers", tuple(self.tiers))
        if type(self.max_sv_length) is not int or self.max_sv_length < 0:
            raise ValueError("max_sv_length must be zero or a positive integer")
        if type(self.use_methylation) is not bool:
            raise ValueError("use_methylation must be true or false")
