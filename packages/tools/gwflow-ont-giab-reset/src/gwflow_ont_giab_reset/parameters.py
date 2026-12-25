import math
from dataclasses import dataclass


@dataclass(frozen=True)
class DepthParameters:
    """The depth to downsample to, and the seed that chooses the reads. Neither has a default.

    Only reads that reach `min_read_quality` count for the depth, because the intake removes the others later.
    """

    depth: float
    seed: int
    min_read_quality: float

    def __post_init__(self):
        for name in ("depth", "min_read_quality"):
            value = getattr(self, name)
            if type(value) not in (int, float) or not math.isfinite(value):
                raise ValueError(f"{name} must be a finite number")
        if self.depth <= 0 or self.min_read_quality < 0:
            raise ValueError("depth must be above 0, and min_read_quality not negative")
        if type(self.seed) is not int or not 0 <= self.seed < 2**31:
            raise ValueError("seed must be a whole number from 0")
