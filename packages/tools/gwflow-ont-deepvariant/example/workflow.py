import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_deepvariant import CallingReference, DeepVariantParameters, Resources, deepvariant
from gwflow_ont_samples import AlignedSample

here = Path(__file__).parent
profile = tomllib.loads((here / "profile.toml").read_text())
gwf = Workflow()
gwf.task(
    deepvariant(
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        reference=CallingReference.from_index("genome.fa", here / "genome.fa.fai", "par.bed"),
        karyotype="karyotype.json",
        parameters=DeepVariantParameters(**profile["deepvariant"]),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="deepvariant",
    key="S1.A3",
    result_dir="S1/A3/deepvariant",
)
