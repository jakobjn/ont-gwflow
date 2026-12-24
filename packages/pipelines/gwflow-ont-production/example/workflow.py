"""The entry file of a production run directory. Copy it there, beside the run.json that `validate` wrote."""

import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_production import load_run, register_production

gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
register_production(gwf, load_run(Path(__file__).with_name("run.json")), image=os.environ.get("WORKFLOW_SIF"))
