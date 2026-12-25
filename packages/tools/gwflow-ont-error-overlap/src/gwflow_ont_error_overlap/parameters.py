from dataclasses import dataclass


@dataclass(frozen=True)
class SharingParameters:
    """When two false calls are the same event. It has no effect on the missed variants, because those have names.

    `max_distance` has no default, because it depends on the kind of variants. `min_similarity` is the shorter length divided by the longer one, and also the share of
    bases that both have in common. Small variants are the same only if they have the same allele.
    """

    max_distance: int
    min_similarity: float = 0.5

    def __post_init__(self):
        if type(self.max_distance) is not int or self.max_distance < 0:
            raise ValueError("max_distance must be a whole number of at least 0")
        if type(self.min_similarity) not in (int, float) or not 0 < self.min_similarity <= 1:
            raise ValueError("min_similarity must be above 0, and at most 1")
