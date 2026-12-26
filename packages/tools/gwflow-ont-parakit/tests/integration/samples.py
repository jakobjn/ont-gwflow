"""One Task for each sample in samples.json."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_parakit import ParakitParameters, ParakitReference, Resources, parakit
from gwflow_ont_samples import AlignedSample

gwf = Workflow()
for key in json.loads(Path("samples.json").read_text()):
    gwf.task(
        parakit(sample=AlignedSample(f"{key}.A3", f"{key}.bam", f"{key}.bam.bai"), reference=ParakitReference("graph.gfa", "nodes.tsv", "config.json", "clinvar.tsv"),
                parameters=ParakitParameters(markers=20), resources=Resources(memory="1g"), image=os.environ["WORKFLOW_SIF"]),
        alias="parakit", key=key, result_dir=key,
    )
