from dataclasses import dataclass


@dataclass(frozen=True)
class MatchParameters:
    """When a structural variant of a database is similar to one of the callset. There are no defaults, because these values belong to the science profile of a pipeline.

    Two variants of one type are similar if both ends are at most `max_distance` bases apart and the shorter one has at least `min_size_ratio` of the length of the longer one,
    or if they cover at least `min_overlap` of each other.
    """

    max_distance: int
    min_size_ratio: float
    min_overlap: float

    def __post_init__(self):
        if type(self.max_distance) is not int or self.max_distance < 0:
            raise ValueError("max_distance must be a number of bases")
        for name in ("min_size_ratio", "min_overlap"):
            value = getattr(self, name)
            if type(value) not in (int, float) or not 0 < value <= 1:
                raise ValueError(f"{name} must be above 0 and at most 1")
