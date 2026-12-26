from dataclasses import dataclass


@dataclass(frozen=True)
class VepParameters:
    """It has no default, because it belongs to the science profile of a pipeline.

    `distance` says how many bases before and after a transcript belong to it.
    """

    distance: int

    def __post_init__(self):
        if type(self.distance) is not int or self.distance < 0:
            raise ValueError("distance must be a number of bases")
