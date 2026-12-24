import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_minimap2 import (
    AlignParameters, AlignResources, IndexParameters, ReferenceFasta, ReferenceIndex, Resources, minimap2_align, minimap2_index,
)
from gwflow_ont_samples import SampleReads

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
image = os.environ.get("WORKFLOW_SIF")
gwf = Workflow()
index = gwf.task(
    minimap2_index(
        reference=ReferenceFasta("genome.fa"),
        parameters=IndexParameters(**profile["index"]),
        resources=Resources(**profile["resources"]["index"]),
        image=image,
    ),
    alias="index",
    key="example",
    result_dir="index",
)
gwf.task(
    minimap2_align(
        reads=SampleReads("S1", {"R1": "reads_1.bam", "R2": "reads_2.bam"}),
        index=ReferenceIndex(index.outputs["minimap2_index"], profile["index"]["preset"]),
        parameters=AlignParameters(**profile["align"]),
        resources=AlignResources(**profile["resources"]["align"]),
        image=image,
    ),
    alias="align",
    key="S1.A3",
    result_dir="align",
)
