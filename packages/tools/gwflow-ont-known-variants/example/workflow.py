import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_known_variants import Collections, MatchParameters, Resources, known_variants

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    known_variants(
        # This step reads only the VCF file of the callset, so this example has no other one.
        callset=IntegratedCallset("S1.A3", vcf="integrated.vcf.gz", tbi="integrated.vcf.gz.tbi", findings="findings.json", unanswered="unanswered.bed.gz", unanswered_tbi="unanswered.bed.gz.tbi",
                                  callable="callable.bed.gz", callable_tbi="callable.bed.gz.tbi", genes="genes.tsv"),
        # Invented records in the formats of the real files. The other collections are missing on purpose.
        collections=Collections(colorsdb_small_vcf="colorsdb_small.vcf.gz", gnomad_small_vcf="gnomad_small.vcf.gz", gnomad_sv_vcf="gnomad_sv.vcf.gz", clinvar_vcf="clinvar.vcf.gz"),
        parameters=MatchParameters(**profile["known_variants"]),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="known_variants",
    key="S1.A3",
    result_dir="S1/A3/known_variants",
)
