import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_cnv_merge import CALLERS, MergeParameters, merge_cnvs

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    merge_cnvs(
        calls={caller: f"{caller}.json" for caller in CALLERS},
        not_assessed={},
        fai="genome.fa.fai",
        parameters=MergeParameters(**profile["merge"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="merge",
    key="S1.A3",
    result_dir="S1/A3/merge",
)
