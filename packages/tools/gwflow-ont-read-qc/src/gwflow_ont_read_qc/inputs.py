from collections.abc import Mapping
from dataclasses import dataclass


@dataclass(frozen=True)
class RunMetrics:
    """The read metrics that the intake Task retained for each run of a sample, by run key."""

    runs: Mapping[str, object]

    def __post_init__(self):
        if not self.runs or not all(self.runs.values()):
            raise ValueError("RunMetrics needs a file for each run")
