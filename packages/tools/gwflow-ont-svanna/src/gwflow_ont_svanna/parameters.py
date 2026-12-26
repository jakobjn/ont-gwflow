from dataclasses import dataclass


@dataclass(frozen=True)
class SvannaParameters:
    """There are no defaults, because these values belong to the science profile of a pipeline.

    A variant is frequent if a collection of SvAnna has one with a larger share than `frequent_share`, and both cover at least `min_overlap` of each other. It then comes after every other one.
    """

    frequent_share: float
    min_overlap: float

    def __post_init__(self):
        for name in ("frequent_share", "min_overlap"):
            value = getattr(self, name)
            if type(value) not in (int, float) or not 0 < value <= 1:
                raise ValueError(f"{name} must be above 0 and at most 1")
