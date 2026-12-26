"""One Task for each sample of samples.json, whose files are in a directory with its name."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_modkit import ImprintedRegions, ModkitParameters, Reference, Resources, modkit
from gwflow_ont_samples import AlignedSample

config = json.loads(Path("samples.json").read_text())
gwf = Workflow()
for sample in config["samples"]:
    gwf.task(
        modkit(
            alignment=AlignedSample(sample, f"{sample}/alignment.bam", f"{sample}/alignment.bam.bai"),
            karyotype=f"{sample}/karyotype.json",
            reference=Reference(f"{sample}/genome.fa", f"{sample}/genome.fa.fai"),
            regions=ImprintedRegions(f"{sample}/regions.tsv", "PatMat v0.0.0"),
            parameters=ModkitParameters(**config["parameters"]),
            resources=Resources(memory="1g"),
            image=os.environ["WORKFLOW_SIF"],
        ),
        alias="modkit",
        key=sample,
        result_dir=sample,
    )
