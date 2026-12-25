from dataclasses import dataclass, fields


@dataclass(frozen=True)
class ErrorTable:
    """The errors of one callset, and the scores that belong to them. Both are outputs of the same Task of a scorer.

    `callset` is the Instance key. The tiers take two callsets with different `error_mode` for independent.
    """

    callset: str
    error_mode: str
    events: object
    scores: object

    def __post_init__(self):
        for item in fields(self):
            if not getattr(self, item.name):
                raise ValueError(f"ErrorTable needs {item.name}")
