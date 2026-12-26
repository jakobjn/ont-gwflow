import json
from importlib.resources import files

from .locus import CLASSES, Locus
from .result import CAUSES, ModuleResult, broken_rules

MODULE_RESULT_SCHEMA = json.loads(files(__package__).joinpath("module-result.schema.json").read_text())
# The text of `ModuleResult`. A Task puts it in front of its own program, which can then write the document.
RESULT_PROGRAM = files(__package__).joinpath("result.py").read_text()

__all__ = ["CAUSES", "CLASSES", "MODULE_RESULT_SCHEMA", "RESULT_PROGRAM", "Locus", "ModuleResult", "broken_rules"]
