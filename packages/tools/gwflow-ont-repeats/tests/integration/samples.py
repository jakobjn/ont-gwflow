"""One Task for each sample of samples.json, whose files are in a directory with its name."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_repeats import Reference, RepeatCatalogue, RepeatParameters, Resources, repeats
from gwflow_ont_samples import AlignedSample

config = json.loads(Path("samples.json").read_text())
gwf = Workflow()
for sample, loci in config["samples"].items():
    gwf.task(
        repeats(
            alignment=AlignedSample(sample, f"{sample}/alignment.bam", f"{sample}/alignment.bam.bai"),
            karyotype=f"{sample}/karyotype.json",
            reference=Reference(f"{sample}/genome.fa", f"{sample}/genome.fa.fai"),
            catalogue=RepeatCatalogue(f"{sample}/catalogue.json", config["version"]),
            parameters=RepeatParameters(loci=loci, **config["parameters"]),
            resources=Resources(memory="1g"),
            image=os.environ["WORKFLOW_SIF"],
        ),
        alias="repeats",
        key=sample,
        result_dir=sample,
    )
