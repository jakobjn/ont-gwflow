from collections.abc import Sequence
from dataclasses import dataclass, fields


def _refuse(record, lowest, shares):
    """`lowest` has the smallest whole number for each value. The others are shares."""
    for name, limit in lowest.items():
        if type(getattr(record, name)) is not int or getattr(record, name) < limit:
            raise ValueError(f"{name} must be an integer of at least {limit}")
    for name in shares:
        if isinstance(getattr(record, name), bool) or not 0 < getattr(record, name) <= 1:
            raise ValueError(f"{name} must be a share above 0, up to 1")


@dataclass(frozen=True)
class CheckParameters:
    """From when on two samples do not fit together, and what a large part without a copy of one parent is. The README explains the values.

    They have no defaults, because they belong to the science profile of a pipeline.
    """

    min_genotype_quality: int
    part_length: int
    min_informative: int
    min_parts: int
    max_shared_errors: float
    fits_up_to: float
    does_not_fit_from: float
    max_equal_share: float
    segment_parts: int
    min_segment_share: float

    def __post_init__(self):
        lowest = dict.fromkeys(("min_genotype_quality", "part_length", "min_informative", "min_parts", "segment_parts"), 1)
        _refuse(self, lowest, [field.name for field in fields(self) if field.name not in lowest])
        if self.fits_up_to >= self.does_not_fit_from:
            raise ValueError("fits_up_to must be below does_not_fit_from, because nobody can tell in between")


@dataclass(frozen=True)
class ComparisonParameters:
    """When two variants are the same, and which reads count. The README explains the values.

    They have no defaults, because they belong to the science profile of a pipeline.
    """

    max_distance: int
    min_similarity: float
    min_overlap: float
    min_mapping_quality: int
    long_run: int
    votes_each_side: int
    min_agreement: float
    modules: Sequence[str]

    def __post_init__(self):
        lowest = {"max_distance": 0, "min_mapping_quality": 0, "long_run": 1, "votes_each_side": 1}
        _refuse(self, lowest, ("min_similarity", "min_overlap", "min_agreement"))
        if self.min_agreement <= 0.5:
            raise ValueError("min_agreement must be above 0.5. Otherwise, the votes can say both")
        if isinstance(self.modules, str):
            raise ValueError("modules must be a list of names")
