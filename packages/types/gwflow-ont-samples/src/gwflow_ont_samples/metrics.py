"""The format of the read metrics that the intake Task retains for each run."""

import json
from importlib.resources import files

READ_METRICS_SCHEMA = json.loads(files(__package__).joinpath("read-metrics.schema.json").read_text())
