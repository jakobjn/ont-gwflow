import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_samples import AlignedSample
from gwflow_ont_verifybamid2 import ContaminationPanel, Resources, verifybamid2_contamination

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    verifybamid2_contamination(
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        panel=ContaminationPanel("panel.UD", "panel.mu", "panel.bed", "genome.fa", "genome.fa.fai"),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="contamination",
    key="S1.A3",
    result_dir="S1/A3/contamination",
)
