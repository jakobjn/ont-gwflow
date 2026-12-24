import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_align_minigraph import ArmParameters, SvGraph, align_minigraph
from gwflow_ont_minigraph import GraphIndex, IndexParameters, Resources, minigraph_index
from gwflow_ont_samples import SampleReads

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
image = os.environ.get("WORKFLOW_SIF")
gwf = Workflow()
index = gwf.task(
    minigraph_index(
        gfa="graph.gfa",
        fai="genome.fa.fai",
        parameters=IndexParameters(**profile["index"]),
        resources=Resources(**profile["resources"]["index"]),
        image=image,
    ),
    alias="index",
    key="tiny",
    result_dir="index",
)
gwf.task(
    align_minigraph(
        reads=SampleReads("S1", {"R1": "reads_1.bam", "R2": "reads_2.bam"}),
        graph=SvGraph(
            gfa="graph.gfa",
            index=GraphIndex(*(index.outputs[name] for name in ("xg", "segments", "contigs"))),
            fai="genome.fa.fai",
        ),
        parameters=ArmParameters(**profile["arm"]),
        resources=profile["resources"]["arm"],
        images={"align": image, "project": image} if image else None,
    ),
    alias="align",
    key="S1.A2",
    result_dir="S1/A2",
)
