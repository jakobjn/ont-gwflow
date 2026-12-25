import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_samples import Callset
from gwflow_ont_spectre import BinDepths, Resources, SpectreParameters, spectre_calls

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    spectre_calls(
        depths=BinDepths("depth.regions.bed.gz", "depth.mosdepth.summary.txt"),
        small_variants=Callset("S1.A3", "small_variants.vcf.gz", "small_variants.vcf.gz.tbi"),
        fasta="genome.fa", fai="genome.fa.fai",
        parameters=SpectreParameters(**profile["spectre"]),
        resources=Resources(memory="2g", walltime="00:10:00"),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="spectre",
    key="S1.A3",
    result_dir="S1/A3/spectre",
)
