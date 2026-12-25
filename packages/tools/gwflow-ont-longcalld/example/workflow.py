import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_longcalld import CallParameters, Reference, Resources, longcalld_call
from gwflow_ont_samples import AlignedSample

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    longcalld_call(
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        reference=Reference("genome.fa", "genome.fa.fai"),
        parameters=CallParameters(**profile["call"]),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="longcalld",
    key="S1.A3",
    result_dir="S1/A3/longcalld",
)
