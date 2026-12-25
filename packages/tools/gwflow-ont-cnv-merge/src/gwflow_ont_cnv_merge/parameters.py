from dataclasses import dataclass


@dataclass(frozen=True)
class MergeParameters:
    """When two calls are one CNV: the share of the shorter call that the other must cover.

    It has no default, because it belongs to the science profile of a pipeline.
    """

    min_overlap: float

    def __post_init__(self):
        if type(self.min_overlap) not in (int, float) or not 0 < self.min_overlap <= 1:
            raise ValueError("min_overlap must be above 0 and at most 1")
