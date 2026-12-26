import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_homozygosity import HomozygosityParameters, homozygosity
from gwflow_ont_samples import Callset

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    homozygosity(
        callset=Callset("S1.A3", "calls.vcf.gz", "calls.vcf.gz.tbi"),
        karyotype="karyotype.json",
        cnvs="cnvs.json",
        contigs={"chr1": 2_000_000, "chr2": 2_000_000},
        parameters=HomozygosityParameters(**profile["homozygosity"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="homozygosity",
    key="S1.A3",
    result_dir="S1/A3/homozygosity",
)
