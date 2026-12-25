from dataclasses import dataclass


@dataclass(frozen=True)
class KaryotypeParameters:
    """When the depth is clear enough. There are no defaults, because these belong to the science profile of a pipeline.

    `max_copy_deviation` is how far a chromosome may be from a whole number of copies. It is below 0.5, where two numbers are
    equally near. `min_autosome_depth` is the lowest depth of two copies that is judged. `bin_size` is the number of bases in the windows
    that are joined to a bin. `bin_quantile` is the low quantile of the bins, such as 0.25, and the high one is as far from the other end.
    """

    max_copy_deviation: float
    min_autosome_depth: float
    bin_size: int
    bin_quantile: float

    def __post_init__(self):
        if any(type(value) not in (int, float) for value in (self.max_copy_deviation, self.min_autosome_depth, self.bin_quantile)):
            raise ValueError("The karyotype parameters must be numbers")
        if not all(0 < value < 0.5 for value in (self.max_copy_deviation, self.bin_quantile)):
            raise ValueError("max_copy_deviation and bin_quantile must be between 0 and 0.5")
        if not 0 < self.min_autosome_depth < float("inf") or type(self.bin_size) is not int or self.bin_size < 1:
            raise ValueError("min_autosome_depth must be positive, and bin_size a positive integer")
