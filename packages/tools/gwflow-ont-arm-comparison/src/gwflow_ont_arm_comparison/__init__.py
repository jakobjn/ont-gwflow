import json
from importlib.resources import files

from .inputs import ArmScores, CpuHours
from .parameters import BootstrapParameters, Criteria
from .resources import Resources
from .task import arm_comparison

CPU_HOURS_SCHEMA = json.loads(files(__package__).joinpath("cpu-hours.schema.json").read_text())

__all__ = ["CPU_HOURS_SCHEMA", "ArmScores", "BootstrapParameters", "CpuHours", "Criteria", "Resources", "arm_comparison"]
