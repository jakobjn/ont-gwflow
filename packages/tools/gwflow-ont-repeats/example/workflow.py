import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_repeats import Reference, RepeatCatalogue, RepeatParameters, repeats
from gwflow_ont_samples import AlignedSample

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    repeats(
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        karyotype="karyotype.json",
        reference=Reference("genome.fa", "genome.fa.fai"),
        catalogue=RepeatCatalogue("catalogue.json", "STRchive v0.0.0"),
        parameters=RepeatParameters(**profile["repeats"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="repeats",
    key="S1.A3",
    result_dir="S1/A3/repeats",
)
