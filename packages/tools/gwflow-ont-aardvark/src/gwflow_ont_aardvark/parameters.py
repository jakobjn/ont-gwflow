from dataclasses import dataclass

CALLERS = "deepvariant", "longcalld"


@dataclass(frozen=True)
class MergeParameters:
    """Whose records describe a small variant in each stratum, and when a small and a structural variant are one event. The README explains each value.

    They have no defaults, because they belong to the science profile of a pipeline.
    """

    tandem_repeats_lead: str
    elsewhere_lead: str
    min_variant_gap: int
    max_compared_length: int
    max_distance: int
    min_sequence_similarity: float

    def __post_init__(self):
        for name in ("tandem_repeats_lead", "elsewhere_lead"):
            if getattr(self, name) not in CALLERS:
                raise ValueError(f"{name} must be one of {', '.join(CALLERS)}")
        for name in ("min_variant_gap", "max_compared_length", "max_distance"):
            if type(getattr(self, name)) is not int or getattr(self, name) < 1:
                raise ValueError(f"{name} must be a positive integer")
        if type(self.min_sequence_similarity) not in (int, float) or not 0 < self.min_sequence_similarity <= 1:
            raise ValueError("min_sequence_similarity must be a number above 0, and at most 1")
