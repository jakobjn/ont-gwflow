import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_modkit import ImprintedRegions, ModkitParameters, Reference, Resources, modkit
from gwflow_ont_samples import AlignedSample

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    modkit(
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        karyotype="karyotype.json",
        reference=Reference("genome.fa", "genome.fa.fai"),
        regions=ImprintedRegions("regions.tsv", "PatMat v0.0.0"),
        parameters=ModkitParameters(**profile["modkit"]),
        resources=Resources(memory="2g"),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="modkit",
    key="S1.A3",
    result_dir="S1/A3/modkit",
)
