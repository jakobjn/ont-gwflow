"""Workflow entry file: one Task for each sample in samples.json, which gives the calls or a reason for each caller."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_cnv_merge import MergeParameters, Resources, merge_cnvs

gwf = Workflow()
for key, sample in json.loads(Path(__file__).with_name("samples.json").read_text()).items():
    gwf.task(
        merge_cnvs(calls={caller: f"{key}/{caller}.json" for caller in sample["callers"]}, not_assessed=sample["not_assessed"], fai="genome.fa.fai",
                   parameters=MergeParameters(0.5), resources=Resources(memory="500m"), image=os.environ["WORKFLOW_SIF"]),
        alias="merge", key=key, result_dir=key,
    )
