from dataclasses import dataclass


@dataclass(frozen=True)
class SpectreParameters:
    """The size of the bins, and the length of the shortest call. There are no defaults, because these belong to the science profile of a pipeline."""

    bin_size: int
    min_length: int

    def __post_init__(self):
        if any(type(value) is not int or value < 1 for value in (self.bin_size, self.min_length)):
            raise ValueError("bin_size and min_length must be positive integers")
