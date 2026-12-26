import re
from dataclasses import dataclass


@dataclass(frozen=True)
class GenotypeParameters:
    """There are no defaults, because these values belong to the science profile of a pipeline.

    `background_region` is a part of the genome without many repeats, such as chr17:72062001-76562000. Locityper learns there how deep the sample is and
    which errors its reads have.
    """

    background_region: str

    def __post_init__(self):
        if not isinstance(self.background_region, str) or not re.fullmatch(r"\S+:\d+-\d+", self.background_region):
            raise ValueError("background_region must be a region such as chr17:72062001-76562000")
