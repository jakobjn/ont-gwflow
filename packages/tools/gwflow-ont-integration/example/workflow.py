import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_integration import Evidence, IntegrationParameters, Reference, Resources, integration
from gwflow_ont_samples import Callset

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    integration(
        evidence=Evidence(
            phased=Callset("S1.A3", "phased.vcf.gz", "phased.vcf.gz.tbi"),
            mosaic=Callset("S1.A3", "mosaic.vcf.gz", "mosaic.vcf.gz.tbi"),
            gvcf="calls.g.vcf.gz",
            cnvs="cnvs.json",
            karyotype="karyotype.json",
            phase_blocks="blocks.bed",
            phase_genes="phase_genes.tsv",
            modules={name: f"modules/{name}.json" for name in ("mitoscope", "never_assessed", "parakit", "repeats", "severus")},
        ),
        reference=Reference(genes_gff3="genes.gff3.gz", par_regions="par.bed"),
        parameters=IntegrationParameters(**profile["integration"]),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="integration",
    key="S1.A3",
    result_dir="S1/A3/integration",
)
