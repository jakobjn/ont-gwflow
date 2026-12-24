import math
from dataclasses import dataclass

LIMITS = "stop_below", "flag_below", "flag_above", "stop_above"  # From the lowest to the highest


@dataclass(frozen=True)
class Rule:
    """How a gate judges one metric: a number by its limits, or a text by the accepted values.

    `action` tells people what to do if the check does not pass. `provisional` marks a check that depends on a value that has
    not been validated. `stated` names an entry of `StatedValues`, whose value is then the only accepted one. With
    `stop_unless_passed`, a flag becomes a stop unless the check of that metric passed.
    """

    action: str
    stop_below: float | None = None
    flag_below: float | None = None
    flag_above: float | None = None
    stop_above: float | None = None
    expected: tuple[str, ...] | None = None
    stated: str | None = None
    otherwise: str | None = None
    stop_unless_passed: str | None = None
    provisional: bool = False

    def __post_init__(self):
        limits = [limit for name in LIMITS if (limit := getattr(self, name)) is not None]
        if not self.action:
            raise ValueError("A rule needs an action")
        if [bool(limits), self.expected is not None, self.stated is not None].count(True) != 1:
            raise ValueError("A rule needs either limits, or expected values, or the name of a stated value")
        if any(type(limit) not in (int, float) or not math.isfinite(limit) for limit in limits) or limits != sorted(limits):
            raise ValueError(f"The limits must be numbers that rise from {LIMITS[0]} to {LIMITS[-1]}")
        if self.expected is not None and (not self.expected or not all(isinstance(value, str) for value in self.expected)):
            raise ValueError("expected must list at least one text")
        if self.otherwise not in ([None] if limits else ["flag", "stop"]):
            raise ValueError("otherwise must be flag or stop for a text, and has no meaning for a number")
