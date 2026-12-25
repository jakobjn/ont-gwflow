import json
from importlib.resources import files

from .genomes import GENOMES, PURPOSES, genome_limitations, purpose_problem
from .truth import TruthSet

SCORES_SCHEMA, SV_SCORES_SCHEMA = (json.loads(files(__package__).joinpath(f"{name}.schema.json").read_text()) for name in ("scores", "sv-scores"))

__all__ = ["GENOMES", "PURPOSES", "SCORES_SCHEMA", "SV_SCORES_SCHEMA", "TruthSet", "genome_limitations", "purpose_problem"]
