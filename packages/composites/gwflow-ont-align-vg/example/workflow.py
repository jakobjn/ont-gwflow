import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_align_vg import RESOURCES, IndexedGraph, SamplingParameters, align_vg
from gwflow_ont_samples import SampleReads
from gwflow_ont_vg_giraffe import GraphReference, Resources, vg_index

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
image = os.environ.get("WORKFLOW_SIF")
gwf = Workflow()
# The reference pipeline makes this index once for each graph.
index = gwf.task(
    vg_index(graph=GraphReference("graph.gbz", "genome.fa.fai"), resources=Resources(**profile["index"]), image=image),
    alias="vg", key="example", result_dir="graph",
)
gwf.task(
    align_vg(
        reads=SampleReads("S1", {"R1": "reads_1.bam", "R2": "reads_2.bam"}),
        graph=IndexedGraph("graph.gbz", index.outputs["haplotype_index"], "genome.fa.fai"),
        parameters=SamplingParameters(**profile["sampling"]),
        resources={child: RESOURCES[child](**options) for child, options in profile["resources"].items()},
        images=dict.fromkeys(RESOURCES, image),
    ),
    alias="align", key="S1.A1", result_dir="align",
)
