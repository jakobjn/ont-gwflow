import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_read_intake import read_intake
from gwflow_ont_samples import Run

run = Run.from_json(json.loads(Path(__file__).with_name("run.json").read_text()))
gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
gwf.task(read_intake(run=run, image=os.environ.get("WORKFLOW_SIF")), alias="intake", key="example", result_dir="intake")
