"""Workflow entry file: one Task for each sample in samples.json, which gives the name of its files."""

import json
import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_cnvpytor import CnvpytorParameters, Resources, SexChromosomeReference, cnvpytor_calls
from gwflow_ont_samples import AlignedSample

HERE = Path(__file__).parent
profile = tomllib.loads((HERE / "profile.toml").read_text())
gwf = Workflow()
for key, sample in json.loads((HERE / "samples.json").read_text()).items():
    bam, karyotype = sample["bam"], sample["karyotype"]
    gwf.task(
        cnvpytor_calls(
            alignment=AlignedSample(key, bam, f"{bam}.bai"), karyotype=karyotype, reference=SexChromosomeReference("genome.fa", "genome.fa.fai", "par.bed"),
            parameters=CnvpytorParameters(**profile["cnvpytor"]), resources=Resources(memory="1g", walltime="00:10:00"),
            image=os.environ["WORKFLOW_SIF"],
        ),
        alias="cnvpytor", key=key, result_dir=key,
    )
