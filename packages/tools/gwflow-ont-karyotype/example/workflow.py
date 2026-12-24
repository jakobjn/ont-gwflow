import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_karyotype import KaryotypeParameters, WindowDepths, karyotype

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    karyotype(
        depths=WindowDepths("windows.bed.gz"),
        parameters=KaryotypeParameters(**profile["karyotype"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="karyotype",
    key="S1.A3",
    result_dir="S1/A3/karyotype",
)
