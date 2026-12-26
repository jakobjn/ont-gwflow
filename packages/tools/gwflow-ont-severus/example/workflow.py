import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_samples import AlignedSample, Callset
from gwflow_ont_severus import Resources, SeverusParameters, severus

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    severus(
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        callset=Callset("S1.A3", "calls.vcf.gz", "calls.vcf.gz.tbi"),
        tandem_repeats="repeats.bed",
        contigs={"chr1": 80_000, "chr2": 80_000},
        parameters=SeverusParameters(**profile["severus"]),
        resources=Resources(cores=2, memory="2g"),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="severus",
    key="S1.A3",
    result_dir="S1/A3/severus",
)
