from dataclasses import dataclass


@dataclass(frozen=True)
class OverlapParameters:
    """`min_length` has no default, because it belongs to the callers of the read depth. A call is true if at least `min_overlap` of its bases have the
    same change in the truth. A variant of the truth is found if such calls cover at least `min_overlap` of its bases."""

    min_length: int
    min_overlap: float = 0.5

    def __post_init__(self):
        if type(self.min_length) is not int or self.min_length < 50:
            raise ValueError("min_length must be a whole number of at least 50")
        if type(self.min_overlap) not in (int, float) or not 0 < self.min_overlap <= 1:
            raise ValueError("min_overlap must be above 0, and at most 1")


@dataclass(frozen=True)
class TruvariParameters:
    """`min_sv_length` has no default, because the callers decide it.

    `max_distance` is what GIAB recommends for its truth of HG002, v5.0q. `min_length_similarity` is the default of Truvari. The default for the bases,
    also 0.7, is too low: Truvari divides the differences by the length of both alleles together, so two unrelated insertions of one length reach 0.65 to 0.8.
    """

    min_sv_length: int
    max_distance: int = 2000
    min_length_similarity: float = 0.7
    min_base_similarity: float = 0.8

    def __post_init__(self):
        if type(self.min_sv_length) is not int or self.min_sv_length < 20:
            raise ValueError("min_sv_length must be a whole number of at least 20")
        if type(self.max_distance) is not int or self.max_distance < 1:
            raise ValueError("max_distance must be a positive whole number")
        for name in ("min_length_similarity", "min_base_similarity"):
            value = getattr(self, name)
            if type(value) not in (int, float) or not 0 < value <= 1:
                raise ValueError(f"{name} must be above 0, and at most 1")
