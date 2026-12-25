import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_samples import AlignedSample
from gwflow_ont_sniffles2 import CallParameters, Reference, Resources, sniffles2_call

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    sniffles2_call(
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        reference=Reference("genome.fa", "genome.fa.fai", "repeats.bed"),
        parameters=CallParameters(**profile["call"]),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="sniffles2",
    key="S1.A3",
    result_dir="S1/A3/sniffles2",
)
