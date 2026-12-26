from dataclasses import dataclass


@dataclass(frozen=True)
class ModkitParameters:
    """Which regions are measured, and with which calls. There are no defaults, because these values belong to the science profile of a pipeline.

    A region needs `min_studies` studies that found it. The share `unsure_calls` of the calls, those with the lowest probabilities, do not count (`--filter-percentile`).
    """

    min_studies: int
    min_mapping_quality: int
    unsure_calls: float

    def __post_init__(self):
        for name, least in (("min_studies", 1), ("min_mapping_quality", 0)):
            if type(getattr(self, name)) is not int or getattr(self, name) < least:
                raise ValueError(f"{name} must be a whole number of at least {least}")
        if type(self.unsure_calls) not in (int, float) or not 0 <= self.unsure_calls < 1:
            raise ValueError("unsure_calls must be at least 0, and below 1")
