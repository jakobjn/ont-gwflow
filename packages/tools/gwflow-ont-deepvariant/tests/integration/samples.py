"""A workflow entry file that calls the variants of every sample of samples.json."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_deepvariant import CallingReference, DeepVariantParameters, Resources, deepvariant
from gwflow_ont_samples import AlignedSample

here = Path(__file__).parent
gwf = Workflow()
for key, sample in json.loads((here / "samples.json").read_text()).items():
    gwf.task(
        deepvariant(
            alignment=AlignedSample(f"{key}.A3", sample["bam"], f"{sample['bam']}.bai"),
            reference=CallingReference.from_index("genome.fa", here / "genome.fa.fai", "par.bed"),
            karyotype=f"karyotypes/{key}.json",
            parameters=DeepVariantParameters("ONT_R104", sample["shards"]),
            resources=Resources(cores=1, memory="500m", gather_memory="500m"),
            image=os.environ["WORKFLOW_SIF"],
        ),
        alias="deepvariant", key=key, result_dir=key,
    )
