"""One Task for each sample in samples.json."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_homozygosity import HomozygosityParameters, Resources, homozygosity
from gwflow_ont_samples import Callset

request = json.loads(Path("samples.json").read_text())
gwf = Workflow()
for key in request["samples"]:
    gwf.task(
        homozygosity(callset=Callset(f"{key}.A3", f"{key}/calls.vcf.gz", f"{key}/calls.vcf.gz.tbi"), karyotype=f"{key}/karyotype.json", cnvs=f"{key}/cnvs.json",
                     contigs=request["contigs"], parameters=HomozygosityParameters(**request["parameters"]), resources=Resources(memory="500m"),
                     image=os.environ["WORKFLOW_SIF"]),
        alias="homozygosity", key=key, result_dir=key,
    )
