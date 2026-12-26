from collections.abc import Mapping
from dataclasses import dataclass

from gwflow_ont_ranked_candidates import RULES

# These rules have a table of their own, because their points depend on more than the rule.
WITH_CASES = {"consequence", "module_finding"}
LOWERS = {"clinvar_benign", "frequent", "common", "check", "annotsv_benign"}


@dataclass(frozen=True)
class RankingParameters:
    """The points of each rule, and the limits. The README explains them. They have no defaults, because they belong to the science profile of a pipeline.

    `points` has every rule except for `consequence` and `module_finding`. `consequences` has the points of each consequence that makes a candidate, by the terms of the Sequence Ontology.
    `findings` has those of each kind of finding, and of `other`.
    """

    points: Mapping[str, int]
    consequences: Mapping[str, int]
    findings: Mapping[str, int]
    frequent_share: float
    common_share: float
    min_number: int
    top_places: int

    def __post_init__(self):
        if self.points.keys() != RULES.keys() - WITH_CASES:
            wrong = sorted(self.points.keys() ^ RULES.keys() - WITH_CASES)
            raise ValueError(f"points must have every rule, and no other name: {', '.join(wrong)}")
        for table in (self.points, self.consequences, self.findings):
            for name, points in table.items():
                if type(points) is not int:
                    raise ValueError(f"The points of {name} must be an integer")
        for name, points in self.points.items():
            if points * (-1 if name in LOWERS else 1) < 0:
                raise ValueError(f"The rule {name} must not {'raise' if name in LOWERS else 'lower'} a candidate, so its points cannot be {points}")
        if not self.consequences or "other" not in self.findings:
            raise ValueError("consequences needs at least one entry, and findings needs the entry other for a kind that has none")
        if not 0 < self.frequent_share < self.common_share < 1:
            raise ValueError("The limits must be shares, with frequent_share below common_share")
        for name in ("min_number", "top_places"):
            if type(getattr(self, name)) is not int or getattr(self, name) < 1:
                raise ValueError(f"{name} must be a positive integer")
