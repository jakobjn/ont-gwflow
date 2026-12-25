import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_call_qc import CountParameters, SampleCalls, count_calls

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    count_calls(
        calls=SampleCalls(
            deepvariant_vcf="deepvariant.vcf.gz",
            deepvariant_gvcf="deepvariant.g.vcf.gz",
            longcalld_small_vcf="longcalld.vcf.gz",
            longcalld_mosaic_vcf="mosaic.vcf.gz",
            sv_vcf="sv.vcf.gz",
            cnvs="cnvs.json",
        ),
        karyotype="karyotype.json",
        fai="genome.fa.fai",
        par_regions="par.bed",
        parameters=CountParameters(**profile["count"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="count",
    key="S1.A3",
    result_dir="S1/A3/count",
)
