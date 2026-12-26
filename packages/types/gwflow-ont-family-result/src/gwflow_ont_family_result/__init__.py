import json
from importlib.resources import files

from .contract import (
    ANSWERS, CAUSES, COPY_BY, INFO, JOINT_COLUMNS, KINDS, NEW_COLUMNS, NOTES, ORIGINS, STATES,
)
from .result import FamilyResult

FAMILY_SCHEMA = json.loads(files(__package__).joinpath("family.schema.json").read_text())
CHECK_SCHEMA = json.loads(files(__package__).joinpath("check.schema.json").read_text())

__all__ = ["ANSWERS", "CAUSES", "CHECK_SCHEMA", "COPY_BY", "FAMILY_SCHEMA", "INFO", "JOINT_COLUMNS", "KINDS", "NEW_COLUMNS", "NOTES", "ORIGINS", "STATES", "FamilyResult"]
