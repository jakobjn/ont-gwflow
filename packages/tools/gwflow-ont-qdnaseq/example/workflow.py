import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_qdnaseq import QdnaseqParameters, Resources, qdnaseq_calls
from gwflow_ont_samples import AlignedSample

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    qdnaseq_calls(
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        bins="bins.rda",
        parameters=QdnaseqParameters(**profile["qdnaseq"]),
        resources=Resources(memory="2g", walltime="00:10:00"),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="qdnaseq",
    key="S1.A3",
    result_dir="S1/A3/qdnaseq",
)
