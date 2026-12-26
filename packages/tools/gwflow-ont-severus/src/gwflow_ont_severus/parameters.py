from dataclasses import dataclass


@dataclass(frozen=True)
class SeverusParameters:
    """How Severus finds rearrangements, and how they are compared with the merged callset. There are no defaults, because these belong to a science profile.

    `min_share` is the smallest share of the reads that must have a change (`--vaf-thr`). `max_junction_distance` is how far apart the reads can place one junction
    (`--bp-cluster-size`). Two calls are of the same junction if both of its places differ by at most `max_distance` bases.
    """

    min_share: float
    min_mapping_quality: int
    min_sv_length: int
    max_junction_distance: int
    max_distance: int

    def __post_init__(self):
        if type(self.min_share) not in (int, float) or not 0 < self.min_share <= 1:
            raise ValueError("min_share must be above 0, and at most 1")
        for name, least in (("min_mapping_quality", 0), ("min_sv_length", 1), ("max_junction_distance", 1), ("max_distance", 0)):
            if type(getattr(self, name)) is not int or getattr(self, name) < least:
                raise ValueError(f"{name} must be a whole number of at least {least}")
