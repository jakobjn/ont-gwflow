import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_vep import Genome, Resources, VepParameters, vep

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    vep(
        # VEP reads only the VCF file of the callset, so this example has no other one.
        callset=IntegratedCallset("S1.A3", vcf="integrated.vcf.gz", tbi="integrated.vcf.gz.tbi", findings="findings.json", unanswered="unanswered.bed.gz", unanswered_tbi="unanswered.bed.gz.tbi",
                                  callable="callable.bed.gz", callable_tbi="callable.bed.gz.tbi", genes="genes.tsv"),
        genome=Genome(fasta="genome.fa", fai="genome.fa.fai", genes_gff3="genes.gff3.gz"),
        parameters=VepParameters(**profile["vep"]),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="vep",
    key="S1.A3",
    result_dir="S1/A3/vep",
)
