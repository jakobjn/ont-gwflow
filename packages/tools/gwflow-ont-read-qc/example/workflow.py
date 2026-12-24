import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_read_qc import Resources, RunMetrics, read_qc
from gwflow_ont_samples import AlignedSample

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    read_qc(
        metrics=RunMetrics({"R1": "run_1.json", "R2": "run_2.json"}),
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="read_qc",
    key="S1.A3",
    result_dir="S1/A3/read_qc",
)
