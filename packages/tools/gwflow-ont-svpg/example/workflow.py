import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_samples import AlignedSample
from gwflow_ont_svpg import CallParameters, Reference, Resources, svpg_call

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    svpg_call(
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        reference=Reference("genome.fa", "genome.fa.fai", "graph.gfa.gz"),
        parameters=CallParameters(**profile["call"]),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="svpg",
    key="S1.A3",
    result_dir="S1/A3/svpg",
)
