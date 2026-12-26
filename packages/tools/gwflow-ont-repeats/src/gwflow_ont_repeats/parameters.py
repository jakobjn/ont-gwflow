from collections.abc import Sequence
from dataclasses import dataclass


@dataclass(frozen=True)
class RepeatParameters:
    """Which loci are judged, and from which reads. There are no defaults, because these values belong to the science profile of a pipeline.

    `loci` holds names of the catalogue. No other locus is looked at, so no file holds a result that nobody asked for. A copy needs `min_reads` reads,
    and a read needs `min_mapping_quality`. LongTR leaves out reads whose mean base quality is below `min_base_quality`.
    """

    loci: Sequence[str]
    min_reads: int
    min_mapping_quality: int
    min_base_quality: int

    def __post_init__(self):
        if isinstance(self.loci, str) or not all(isinstance(name, str) for name in self.loci):
            raise ValueError("loci must be a list of names")
        for name, least in (("min_reads", 1), ("min_mapping_quality", 0), ("min_base_quality", 0)):
            if type(getattr(self, name)) is not int or getattr(self, name) < least:
                raise ValueError(f"{name} must be a whole number of at least {least}")
