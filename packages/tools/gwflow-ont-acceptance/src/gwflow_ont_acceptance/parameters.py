import json
from collections.abc import Mapping
from dataclasses import dataclass
from datetime import date
from importlib.resources import files
from pathlib import Path

from gwflow_ont_samples import schema_problems
from gwflow_ont_scores import FINAL_CALLSET

# Keys that the report assigns to a finding. Other keys can describe a narrower class of the laboratory's own.
SCORE_TYPES = {
    "snv": {"SNP"}, "indel": {"INDEL"}, "deletion": {"DEL"}, "insertion": {"INS"}, "duplication": {"DUP"},
    "copy_number": {"DEL", "DUP"}, "inversion": {"INV"}, "translocation": {"BND"},
    # No row from either scorer measures these findings.
    "repeat_expansion": set(), "mosaic": set(), "mitochondrial": set(), "karyotype": set(),
}


def read_document(path, schema):
    """A document that a person wrote. Every problem in it is reported at once."""
    try:
        document = json.loads(Path(path).read_text())
    except (OSError, ValueError, RecursionError) as error:
        raise ValueError(f"{path} cannot be read: {error}") from error
    if problems := schema_problems(document, json.loads(files(__package__).joinpath(schema).read_text())):
        raise ValueError("\n  ".join([f"{path} cannot be used:", *problems]))
    return document


def repeated(names):
    return sorted({name for name in names if names.count(name) > 1})


@dataclass(frozen=True)
class Criteria:
    """The targets of the laboratory for every class of variants. They are its decision, so nothing in them has a default."""

    document: Mapping

    @classmethod
    def load(cls, path):
        return cls(read_document(path, "criteria.schema.json"))

    def __post_init__(self):
        date.fromisoformat(self.document["fixed_on"])
        if names := repeated(self.keys):
            raise ValueError(f"The criteria have more than one class {', '.join(names)}")
        for entry in self.document["classes"]:
            key, scores = entry["key"], entry["scores"]
            if scores and scores["callset"] != FINAL_CALLSET:
                raise ValueError(f"The class {key} names the callset {scores['callset']}, but a report is made of {FINAL_CALLSET}")
            if scores and key in SCORE_TYPES and scores["type"] not in SCORE_TYPES[key]:
                raise ValueError(f"The class {key} cannot use {scores['type']} scores")
            for name in ("sensitivity", "precision"):
                criterion = entry[name]
                if criterion is None:
                    continue
                if not 0 < criterion["target"] < 1:
                    raise ValueError(f"The class {entry['key']} needs a target above 0 and below 1 for the {name}. No number of variants shows 1.")
                if criterion["shown_by"] == "scores" and entry["scores"] is None:
                    raise ValueError(f"The class {entry['key']} is shown by scores, so it must name them")

    @property
    def keys(self):
        return [entry["key"] for entry in self.document["classes"]]
