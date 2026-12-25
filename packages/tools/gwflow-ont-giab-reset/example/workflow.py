import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_giab_reset import AlignedRun, DepthParameters, GenomeRuns, Reference, Resources, giab_reads

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    giab_reads(
        genome=GenomeRuns("HG001", {"R1": AlignedRun(**profile["run"])}),
        reference=Reference("genome.fa"),
        parameters=DepthParameters(**profile["depth"]),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="reads",
    key="HG001",
    result_dir="HG001/reads",
)
