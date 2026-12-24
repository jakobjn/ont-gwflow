from dataclasses import dataclass


@dataclass(frozen=True)
class DepthParameters:
    """The lowest mapping quality of an alignment that counts. It has no default, because it belongs to the science profile of a pipeline."""

    min_mapping_quality: int

    def __post_init__(self):
        if type(self.min_mapping_quality) is not int or not 0 <= self.min_mapping_quality <= 254:
            raise ValueError("min_mapping_quality must be a whole number from 0 to 254")
