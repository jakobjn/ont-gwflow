import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_parakit import ParakitParameters, ParakitReference, parakit
from gwflow_ont_samples import AlignedSample

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    parakit(
        sample=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        reference=ParakitReference("graph.gfa", "nodes.tsv", "config.json", "clinvar.tsv"),
        parameters=ParakitParameters(**profile["parakit"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="parakit",
    key="S1.A3",
    result_dir="S1/A3/parakit",
)
