import json
from importlib.resources import files

from .genomes import GENOMES, PURPOSES, genome_limitations, purpose_problem
from .truth import TruthSet

SCORES_SCHEMA, SV_SCORES_SCHEMA, ERROR_OVERLAP_SCHEMA = (
    json.loads(files(__package__).joinpath(f"{name}.schema.json").read_text()) for name in ("scores", "sv-scores", "error-overlap"))

__all__ = ["ERROR_OVERLAP_SCHEMA", "GENOMES", "PURPOSES", "SCORES_SCHEMA", "SV_SCORES_SCHEMA", "TruthSet", "genome_limitations", "purpose_problem"]
