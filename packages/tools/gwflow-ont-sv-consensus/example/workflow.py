import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_samples import AlignedSample, Callset
from gwflow_ont_sv_consensus import ConsensusParameters, Reference, Resources, SvCallsets, sv_consensus

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    sv_consensus(
        callsets=SvCallsets(**{caller: Callset("S1.A3", f"{caller}.vcf.gz", f"{caller}.vcf.gz.tbi")
                               for caller in ("sniffles2", "cutesv", "svpg", "longcalld")}),
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        reference=Reference("genome.fa", "genome.fa.fai", "par.bed"),
        karyotype="karyotype.json",
        parameters=ConsensusParameters(**profile["consensus"]),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="consensus",
    key="S1.A3",
    result_dir="S1/A3/sv-consensus",
)
