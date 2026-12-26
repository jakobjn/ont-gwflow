import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_samples import SampleReads
from gwflow_ont_vg_giraffe import (
    CountResources, GraphReference, Resources, SamplingInputs, SamplingParameters, giraffe_index, giraffe_surject, kmc_count, vg_haplotypes, vg_index,
)

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
resources = profile["resources"]
image = os.environ.get("WORKFLOW_SIF")
reads = SampleReads("S1", {"R1": "reads_1.bam", "R2": "reads_2.bam"})
gwf = Workflow()
index = gwf.task(
    vg_index(graph=GraphReference("graph.gbz", "genome.fa.fai"), resources=Resources(**resources["index"]), image=image),
    alias="index", key="example", result_dir="index",
)
gwf.task(
    giraffe_index(graph=GraphReference("graph.gbz", "genome.fa.fai"), resources=Resources(**resources["index"]), image=image),
    alias="giraffe_index", key="example", result_dir="giraffe_index",
)
count = gwf.task(kmc_count(reads=reads, resources=CountResources(**resources["count"]), image=image),
                 alias="count", key="S1", result_dir="count")
sample = gwf.task(
    vg_haplotypes(
        inputs=SamplingInputs("graph.gbz", index.outputs["haplotype_index"], count.outputs["kmers"]),
        parameters=SamplingParameters(**profile["sampling"]),
        resources=Resources(**resources["sample"]),
        image=image,
    ),
    alias="sample", key="S1", result_dir="sample",
)
gwf.task(
    giraffe_surject(reads=reads, graph=GraphReference(sample.outputs["graph"], "genome.fa.fai"),
                    resources=Resources(**resources["map"]), image=image),
    alias="map", key="S1", result_dir="map",
)
