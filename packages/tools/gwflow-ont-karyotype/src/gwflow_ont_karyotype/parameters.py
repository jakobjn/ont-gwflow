from dataclasses import dataclass


@dataclass(frozen=True)
class KaryotypeParameters:
    """When the depth is clear enough. There are no defaults, because these belong to the science profile of a pipeline.

    `max_copy_deviation` is how far a chromosome may be from a whole number of copies. It is below 0.5, where two numbers are
    equally near. `min_autosome_depth` is the lowest depth of two copies that is judged.
    """

    max_copy_deviation: float
    min_autosome_depth: float

    def __post_init__(self):
        if any(type(value) not in (int, float) for value in (self.max_copy_deviation, self.min_autosome_depth)):
            raise ValueError("The karyotype parameters must be numbers")
        if not 0 < self.max_copy_deviation < 0.5 or not 0 < self.min_autosome_depth < float("inf"):
            raise ValueError("max_copy_deviation must be between 0 and 0.5, and min_autosome_depth must be positive")
