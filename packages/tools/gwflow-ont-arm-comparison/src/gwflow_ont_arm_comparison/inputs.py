from collections.abc import Mapping, Sequence
from dataclasses import dataclass, fields

from gwflow_ont_scores import purpose_problem

from .parameters import read_document


@dataclass(frozen=True)
class ArmScores:
    """The scores of one callset of one arm, and where each variant is.

    `stage` and `scorer` say which callset was scored with what, such as resolve_pass and happy. `scores` is the document of scores. `places` is an output of the
    same Task: the annotated VCF of hap.py or vcfdist, or the table of events of Truvari or the CNV scorer.
    """

    genome: str
    arm: str
    stage: str
    scorer: str
    scores: object
    places: object

    def __post_init__(self):
        for item in fields(self):
            if not getattr(self, item.name):
                raise ValueError(f"ArmScores needs {item.name}")
        if problem := purpose_problem(self.genome, "fit"):
            raise ValueError(problem)

    @property
    def name(self):
        return f"{self.genome}/{self.arm}/{self.stage}/{self.scorer}"


@dataclass(frozen=True)
class CpuHours:
    """What the arms cost, from the accounting of Slurm."""

    rows: Sequence[Mapping]
    limitations: Sequence[str]

    @classmethod
    def load(cls, paths):
        documents = [read_document(path, "cpu-hours.schema.json") for path in paths]
        return cls([row for document in documents for row in document["rows"]],
                   list(dict.fromkeys(text for document in documents for text in document["limitations"])))

    def __post_init__(self):
        names = [(row["genome"], row["arm"], row["steps"]) for row in self.rows]
        if len(set(names)) < len(names):
            raise ValueError("The CPU hours name the same genome, arm, and steps twice")
