import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_exomiser import Data, ExomiserParameters, Resources, exomiser
from gwflow_ont_integrated_callset import IntegratedCallset

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    exomiser(
        # Exomiser needs only the VCF file of the callset, so this example has no other one.
        callset=IntegratedCallset("S1.A3", vcf="integrated.vcf.gz", tbi="integrated.vcf.gz.tbi", findings="findings.json", unanswered="unanswered.bed.gz", unanswered_tbi="unanswered.bed.gz.tbi",
                                  callable="callable.bed.gz", callable_tbi="callable.bed.gz.tbi", genes="genes.tsv"),
        referral="referral.json",
        # Only the program that stands in for Exomiser in the tests can read these two.
        data=Data("genome.zip", "phenotype.zip"),
        parameters=ExomiserParameters(**profile["exomiser"]),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="exomiser",
    key="S1.A3",
    result_dir="S1/A3/exomiser",
)
