from dataclasses import dataclass


@dataclass(frozen=True)
class ArmParameters:
    """Neither has a default, because both belong to the science profile of a pipeline. `projection` turns the pilot on."""

    preset: str
    projection: bool

    def __post_init__(self):
        if type(self.projection) is not bool:
            raise TypeError("projection must be true or false")
