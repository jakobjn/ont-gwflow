from dataclasses import dataclass, fields


@dataclass(frozen=True)
class CnvpytorParameters:
    """The size of a bin, and the limits of a call. There are no defaults, because these belong to the science profile of a pipeline.

    CNVpytor misjudges the normal depth if a bin has few reads, so a region below `min_reads_per_bin` is not assessed.
    `max_low_mapq_fraction` limits the share of reads with a mapping quality of 0, and `max_gap_fraction` the share of unknown bases.
    """

    bin_size: int
    min_reads_per_bin: float
    max_p_value: float
    max_low_mapq_fraction: float
    max_gap_fraction: float

    def __post_init__(self):
        if any(type(getattr(self, field.name)) not in (int, float) for field in fields(self)):
            raise ValueError("The CNVpytor parameters must be numbers")
        if type(self.bin_size) is not int or self.bin_size < 100 or self.bin_size % 100:
            raise ValueError("bin_size must be a multiple of 100")
        if not 0 < self.min_reads_per_bin < float("inf"):
            raise ValueError("min_reads_per_bin must be positive")
        if not all(0 < limit <= 1 for limit in (self.max_p_value, self.max_low_mapq_fraction, self.max_gap_fraction)):
            raise ValueError("The limits of a call must be above 0 and at most 1")
