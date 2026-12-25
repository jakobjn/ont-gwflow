import json
from importlib.resources import files

from .genomes import GENOMES, PURPOSES, genome_limitations, purpose_problem
from .truth import TruthSet

SCORES_SCHEMA = json.loads(files(__package__).joinpath("scores.schema.json").read_text())

__all__ = ["GENOMES", "PURPOSES", "SCORES_SCHEMA", "TruthSet", "genome_limitations", "purpose_problem"]
