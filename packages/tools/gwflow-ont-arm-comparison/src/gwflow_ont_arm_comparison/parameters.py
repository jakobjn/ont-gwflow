import json
from collections.abc import Mapping
from dataclasses import dataclass
from datetime import date
from importlib.resources import files
from itertools import product
from pathlib import Path

from gwflow_ont_samples import schema_problems


def read_document(path, schema):
    """A document of a person or of another program. Every problem in it is reported at once."""
    try:
        document = json.loads(Path(path).read_text())
    except (OSError, ValueError, RecursionError) as error:
        raise ValueError(f"{path} cannot be read: {error}") from error
    if problems := schema_problems(document, json.loads(files(__package__).joinpath(schema).read_text())):
        raise ValueError("\n  ".join([f"{path} cannot be used:", *problems]))
    return document


@dataclass(frozen=True)
class Criteria:
    """Which scores decide, and how much worse an arm may be in each. This is a decision of the laboratory, so nothing in it has a default."""

    document: Mapping

    @classmethod
    def load(cls, path):
        return cls(read_document(path, "criteria.schema.json"))

    def __post_init__(self):
        date.fromisoformat(self.document["fixed_on"])
        names = [(score["stage"], score["scorer"]) for score in self.document["scores"]]
        if len(set(names)) < len(names):
            raise ValueError("The criteria name the same stage and scorer twice")
        margins = [(name, entry) for name, score in zip(names, self.document["scores"]) for entry in score["margins"] or []]
        for name, entry in margins:
            for metric in ("recall", "precision"):
                if entry[metric] is not None and not 0 < entry[metric] < 1:
                    raise ValueError(f"The margin of the {metric} of {'/'.join(name)} must be above 0 and below 1. No number of variants shows that two arms are equal.")
        rows = [(*name, *row) for name, entry in margins for row in product(entry["strata"], entry["types"], entry["sizes"])]
        if twice := sorted({"/".join(row) for row in rows if rows.count(row) > 1}):
            raise ValueError(f"The criteria have two margins for {', '.join(twice)}")
        if all(entry[metric] is None for _, entry in margins for metric in ("recall", "precision")):
            raise ValueError("The criteria have no margin, so nothing would decide")


@dataclass(frozen=True)
class BootstrapParameters:
    """How the intervals are made. The README says how the defaults were chosen.

    A window of `block_length` bases is drawn as one piece, with all its variants. Rows with variants in fewer than `min_windows` windows are not judged.
    """

    block_length: int = 100_000
    replicates: int = 10_000
    min_windows: int = 50

    def __post_init__(self):
        for name, lowest in (("block_length", 1), ("replicates", 1000), ("min_windows", 2)):
            value = getattr(self, name)
            if type(value) is not int or value < lowest:
                raise ValueError(f"{name} must be a whole number of at least {lowest}")
