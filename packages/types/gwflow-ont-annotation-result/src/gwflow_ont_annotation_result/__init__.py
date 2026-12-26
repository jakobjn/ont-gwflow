import json
from importlib.resources import files

from .result import AnnotationFiles

ANNOTATION_SCHEMA, LINE_SCHEMA = (json.loads(files(__package__).joinpath(f"{name}.schema.json").read_text()) for name in ("annotation", "line"))
# The text that reads a callset and writes such a result. A Task puts it in front of its own program.
ANNOTATION_PROGRAM = files(__package__).joinpath("program.py").read_text()

__all__ = ["ANNOTATION_PROGRAM", "ANNOTATION_SCHEMA", "LINE_SCHEMA", "AnnotationFiles"]
