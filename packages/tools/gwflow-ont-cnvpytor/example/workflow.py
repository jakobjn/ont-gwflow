import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_cnvpytor import CnvpytorParameters, Resources, SexChromosomeReference, cnvpytor_calls
from gwflow_ont_samples import AlignedSample

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    cnvpytor_calls(
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        karyotype="karyotype.json",
        reference=SexChromosomeReference("genome.fa", "genome.fa.fai", "par.bed"),
        parameters=CnvpytorParameters(**profile["cnvpytor"]),
        resources=Resources(memory="1g", walltime="00:10:00"),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="cnvpytor",
    key="S1.A3",
    result_dir="S1/A3/cnvpytor",
)
