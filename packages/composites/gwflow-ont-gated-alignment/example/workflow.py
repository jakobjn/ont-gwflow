import json
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_gated_alignment import GateParameters, GateReferences, gated_alignment
from gwflow_ont_minimap2 import AlignParameters, IndexParameters, ReferenceFasta, ReferenceIndex, Resources, minimap2_index
from gwflow_ont_quality_gate import StatedValues
from gwflow_ont_read_qc import RunMetrics
from gwflow_ont_samples import Genotype, SampleReads

here = Path(__file__).parent
profile = tomllib.loads((here / "profile.toml").read_text())
images = profile.get("images", {})
gwf = Workflow()
index = gwf.task(
    minimap2_index(
        reference=ReferenceFasta("genome.fa"),
        parameters=IndexParameters("lr:hq"),
        resources=Resources(**profile["resources"]["index"]),
        image=images.get("align"),
    ),
    alias="index",
    key="tiny",
    result_dir="index",
)
gwf.task(
    gated_alignment(
        reads=SampleReads("S1", {"R1": "reads_1.bam"}),
        read_metrics=RunMetrics({"R1": "reads_1.json"}),
        index=ReferenceIndex(index.outputs["minimap2_index"], "lr:hq"),
        references=GateReferences(
            fasta="genome.fa",
            fai="genome.fa.fai",
            identity_sites="sites.vcf.gz",
            contamination_ud="panel.UD",
            contamination_mu="panel.mu",
            contamination_bed="panel.bed",
            depth_regions="windows.bed",
        ),
        genotype=Genotype(**json.loads((here / "genotype.json").read_text())),
        stated=StatedValues(json.loads((here / "referral.json").read_text()), {"referral": "referral.json"}),
        alignment=AlignParameters("lr:hq"),
        parameters=GateParameters(**profile["gate"]),
        resources=profile["resources"]["align"],
        images=images,
    ),
    alias="align",
    key="S1.A3",
    result_dir="S1/A3",
)
