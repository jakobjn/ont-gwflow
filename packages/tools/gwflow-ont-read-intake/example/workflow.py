import json
import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_read_intake import FilterParameters, Resources, read_intake
from gwflow_ont_samples import Run

here = Path(__file__).resolve().parent
run = Run.from_json(json.loads((here / "run.json").read_text()))
profile = tomllib.loads((here / "profile.toml").read_text())
gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
gwf.task(
    read_intake(
        run=run,
        parameters=FilterParameters(**profile["filter"]),
        resources=Resources(cores=2),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="intake",
    key="example",
    result_dir="intake",
)
