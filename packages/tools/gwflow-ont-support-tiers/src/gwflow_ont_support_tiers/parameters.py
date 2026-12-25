from dataclasses import dataclass

ERROR_MODES = "pileup", "phased_consensus"


@dataclass(frozen=True)
class TierParameters:
    """Which evidence counts as independent, and when the read depth is evidence for a deletion or a duplication. The README explains each value.

    They have no defaults, because they belong to the science profile of a pipeline.
    """

    deepvariant_error_mode: str
    min_depth_overlap: float
    min_depth_visible_length: int

    def __post_init__(self):
        if self.deepvariant_error_mode not in ERROR_MODES:
            raise ValueError(f"deepvariant_error_mode must be one of {', '.join(ERROR_MODES)}")
        if type(self.min_depth_overlap) not in (int, float) or not 0 < self.min_depth_overlap <= 1:
            raise ValueError("min_depth_overlap must be a number above 0, and at most 1")
        if type(self.min_depth_visible_length) is not int or self.min_depth_visible_length < 1:
            raise ValueError("min_depth_visible_length must be a positive integer")
