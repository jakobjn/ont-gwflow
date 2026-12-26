"""One Task for each sample of samples.json, whose files are in a directory with its name."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_samples import AlignedSample, Callset
from gwflow_ont_severus import Resources, SeverusParameters, severus

config = json.loads(Path("samples.json").read_text())
gwf = Workflow()
for sample in config["samples"]:
    gwf.task(
        severus(
            alignment=AlignedSample(sample, f"{sample}/alignment.bam", f"{sample}/alignment.bam.bai"),
            callset=Callset(sample, f"{sample}/calls.vcf.gz", f"{sample}/calls.vcf.gz.tbi"),
            tandem_repeats="repeats.bed",
            contigs=config["contigs"],
            parameters=SeverusParameters(**config["parameters"]),
            resources=Resources(cores=2, memory="1g"),
            image=os.environ["WORKFLOW_SIF"],
        ),
        alias="severus",
        key=sample,
        result_dir=sample,
    )
