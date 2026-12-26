import json
from importlib.resources import files

from .contract import (
    FREQUENCY_STATES, INFO, KINDS, MATCHES, NOT_RANKED, NOT_USED, PARTNER_PHASES, READS, RULES, TOOL_STATES, TRANSCRIPT_CHOICES, UNITS,
)
from .ranked import RankedCandidates

CANDIDATE_SCHEMA, RANKING_SCHEMA = (json.loads(files(__package__).joinpath(f"{name}.schema.json").read_text()) for name in ("candidate", "ranking"))

__all__ = ["CANDIDATE_SCHEMA", "FREQUENCY_STATES", "INFO", "KINDS", "MATCHES", "NOT_RANKED", "NOT_USED", "PARTNER_PHASES", "RANKING_SCHEMA", "READS", "RULES", "TOOL_STATES",
           "TRANSCRIPT_CHOICES", "UNITS", "RankedCandidates"]
