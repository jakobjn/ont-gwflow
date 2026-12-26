"""One Task for each sample of samples.json, whose files are in a directory with its name."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_integration import Evidence, IntegrationParameters, Reference, integration
from gwflow_ont_samples import Callset

given = json.loads(Path("samples.json").read_text())
gwf = Workflow()
for sample, modules in given["samples"].items():
    evidence = Evidence(
        phased=Callset(sample, f"{sample}/phased.vcf.gz", f"{sample}/phased.vcf.gz.tbi"),
        mosaic=Callset(sample, f"{sample}/mosaic.vcf.gz", f"{sample}/mosaic.vcf.gz.tbi"),
        gvcf=f"{sample}/calls.g.vcf.gz",
        cnvs=f"{sample}/cnvs.json",
        karyotype=f"{sample}/karyotype.json",
        phase_blocks=f"{sample}/blocks.bed",
        phase_genes=f"{sample}/genes.tsv",
        modules={name: f"{sample}/modules/{name}.json" for name in modules},
    )
    gwf.task(
        integration(evidence=evidence, reference=Reference("genes.gff3.gz", "par.bed"), parameters=IntegrationParameters(**given["parameters"]), image=os.environ["WORKFLOW_SIF"]),
        alias="integration", key=sample, result_dir=sample)
