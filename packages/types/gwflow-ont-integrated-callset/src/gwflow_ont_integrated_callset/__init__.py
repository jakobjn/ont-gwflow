import json
from importlib.resources import files

from .callset import IntegratedCallset
from .contract import (
    CLASSES, GENE_COLUMNS, INFO, MODULE_ANSWERS, QUESTIONS, REASONS, UNANSWERED_COLUMNS, WHY_CHECK, ZYGOSITIES,
)

FINDINGS_SCHEMA = json.loads(files(__package__).joinpath("findings.schema.json").read_text())

__all__ = ["CLASSES", "FINDINGS_SCHEMA", "GENE_COLUMNS", "INFO", "MODULE_ANSWERS", "QUESTIONS", "REASONS", "UNANSWERED_COLUMNS", "WHY_CHECK", "ZYGOSITIES",
           "IntegratedCallset"]
