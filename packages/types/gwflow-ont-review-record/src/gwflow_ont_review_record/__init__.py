import json
from importlib.resources import files

from .rules import broken_rules

REVIEW_SCHEMA = json.loads(files(__package__).joinpath("review-record.schema.json").read_text())
REVIEW_VERSION = REVIEW_SCHEMA["properties"]["schema_version"]["const"]
# The report job checks the decisions again, using the same function as the frontend.
DECISIONS_PROGRAM = files(__package__).joinpath("decisions.py").read_text()

__all__ = ["DECISIONS_PROGRAM", "REVIEW_SCHEMA", "REVIEW_VERSION", "broken_rules"]
