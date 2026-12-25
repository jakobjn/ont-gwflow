"""Workflow entry file: one Task for each sample in samples.json, which says whether it has the file with the pseudoautosomal regions."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_call_qc import CountParameters, Resources, SampleCalls, count_calls

gwf = Workflow()
for key, with_par in json.loads(Path(__file__).with_name("samples.json").read_text()).items():
    calls = {"deepvariant_vcf": "deepvariant.vcf.gz", "deepvariant_gvcf": "deepvariant.g.vcf.gz", "longcalld_small_vcf": "longcalld.vcf.gz",
             "longcalld_mosaic_vcf": "mosaic.vcf.gz", "sv_vcf": "sv.vcf.gz", "cnvs": "cnvs.json"}
    gwf.task(
        count_calls(calls=SampleCalls(**{name: f"{key}/{file}" for name, file in calls.items()}), karyotype=f"{key}/karyotype.json", fai="genome.fa.fai",
                    par_regions="par.bed" if with_par else None, parameters=CountParameters(min_callable_genotype_quality=20, min_snvs_for_ratios=4),
                    resources=Resources(memory="500m", walltime="00:05:00"), image=os.environ["WORKFLOW_SIF"]),
        alias="count", key=key, result_dir=key,
    )
