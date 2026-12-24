from collections.abc import Mapping
from dataclasses import dataclass


@dataclass(frozen=True)
class StatedValues:
    """What the referral states, by name, and the external files that say so.

    A Logical input carries the values. So no command line shows them, and other changes in the files keep Reuse.
    The value "unknown" leaves its check unassessed.
    """

    values: Mapping[str, str]
    files: Mapping[str, object]

    def __post_init__(self):
        if not self.values or not all(isinstance(value, str) and value for value in self.values.values()):
            raise ValueError("StatedValues needs a text for each value")
