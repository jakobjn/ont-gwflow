"""One Task for each sample in samples.json."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_mitoscope import MitoscopeParameters, MitoscopeReference, Resources, mitoscope
from gwflow_ont_samples import AlignedSample

request = json.loads(Path("samples.json").read_text())
gwf = Workflow()
for key in request["samples"]:
    gwf.task(
        mitoscope(sample=AlignedSample(f"{key}.A3", f"{key}.bam", f"{key}.bam.bai"),
                  reference=MitoscopeReference("genome.fa", "genome.fa.fai", "MT.fasta", "MT.kmc_pre", "MT.kmc_suf"),
                  parameters=MitoscopeParameters(**request["parameters"]), resources=Resources(memory="1g"), image=os.environ["WORKFLOW_SIF"]),
        alias="mitoscope", key=key, result_dir=key,
    )
