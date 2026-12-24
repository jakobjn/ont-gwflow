import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_minigraph import (
    AlignParameters, GraphIndex, IndexParameters, Resources, gaf_projection, minigraph_align, minigraph_index,
)
from gwflow_ont_samples import SampleReads

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
resources = {stage: Resources(**options) for stage, options in profile["resources"].items()}
image = os.environ.get("WORKFLOW_SIF")
reads = SampleReads("S1", {"R1": "reads_1.bam", "R2": "reads_2.bam"})
gwf = Workflow()
index = gwf.task(
    minigraph_index(
        gfa="graph.gfa",
        fai="genome.fa.fai",
        parameters=IndexParameters(**profile["index"]),
        resources=resources["index"],
        image=image,
    ),
    alias="index",
    key="tiny",
    result_dir="index",
)
aligned = gwf.task(
    minigraph_align(
        reads=reads,
        gfa="graph.gfa",
        parameters=AlignParameters(**profile["align"]),
        resources=resources["align"],
        image=image,
    ),
    alias="align",
    key="S1.A2",
    result_dir="align",
)
projected = gwf.task(
    gaf_projection(
        reads=reads,
        gaf=aligned.outputs["gaf"],
        index=GraphIndex(*(index.outputs[name] for name in ("xg", "segments", "contigs"))),
        fai="genome.fa.fai",
        resources=resources["project"],
        image=image,
    ),
    alias="project",
    key="S1.A2",
    result_dir="project",
)
