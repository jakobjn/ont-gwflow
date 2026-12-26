import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_mitoscope import MitoscopeParameters, MitoscopeReference, mitoscope
from gwflow_ont_samples import AlignedSample

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    mitoscope(
        sample=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        reference=MitoscopeReference("genome.fa", "genome.fa.fai", "MT.fasta", "MT.kmc_pre", "MT.kmc_suf"),
        parameters=MitoscopeParameters(**profile["mitoscope"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="mitoscope",
    key="S1.A3",
    result_dir="S1/A3/mitoscope",
)
