"""A workflow entry file with the gated alignment of each sample of samples.json. `use` stands for a caller."""

import json
import tomllib
from dataclasses import replace
from pathlib import Path

from gwflow import Task, Workflow, shell, task_template
from gwflow_ont_gated_alignment import GateParameters, GateReferences, gated_alignment
from gwflow_ont_minimap2 import AlignParameters, IndexParameters, ReferenceFasta, ReferenceIndex, Resources, minimap2_index
from gwflow_ont_quality_gate import StatedValues
from gwflow_ont_read_qc import RunMetrics
from gwflow_ont_samples import Genotype, SampleReads

here = Path(__file__).parent
profile = tomllib.loads((here / "profile.toml").read_text())
images = json.loads((here / "images.json").read_text())
everything = GateReferences("genome.fa", "genome.fa.fai", identity_sites="sites.vcf.gz", contamination_ud="panel.UD", contamination_mu="panel.mu",
                            contamination_bed="panel.bed", depth_regions="windows.bed")


@task_template
def use(bam):
    task = Task(inputs=[bam])
    target = task.target("use", inputs=[bam], outputs=["used.txt"])
    target << shell("wc -c < {bam} > used.txt", bam=bam)
    task.retain("used", source=target.output("used.txt"), path="used.txt")
    return task


gwf = Workflow(defaults={"cores": 1, "memory": "200m", "walltime": "00:05:00"})
index = gwf.task(minimap2_index(reference=ReferenceFasta("genome.fa"), parameters=IndexParameters("lr:hq"),
                                resources=Resources(**profile["resources"]["index"]), image=images["align"]), alias="index", result_dir="index")
for key, sample in json.loads((here / "samples.json").read_text()).items():
    gated = gwf.task(
        gated_alignment(
            reads=SampleReads(key, {"R1": f"{key}.bam"}),
            read_metrics=RunMetrics({"R1": f"{key}.json"}),
            index=ReferenceIndex(index.outputs["minimap2_index"], "lr:hq"),
            references=everything if sample["all_references"] else replace(everything, **dict.fromkeys(
                ["identity_sites", "contamination_ud", "contamination_mu", "contamination_bed", "depth_regions"])),
            genotype=Genotype(**sample["genotype"]) if sample["genotype"] else None,
            stated=StatedValues({"sex": sample["sex"]}, {"manifest": "samples.json"}),
            alignment=AlignParameters("lr:hq"),
            parameters=GateParameters(**profile["gate"]),
            resources=profile["resources"]["align"],
            images=images,
        ),
        alias="align", key=f"{key}.A3", result_dir=f"{key}/A3",
    )
    gwf.task(use(gated.outputs["bam"]), alias="use", key=key, result_dir=f"{key}/use")
