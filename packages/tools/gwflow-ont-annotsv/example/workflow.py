import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_annotsv import Annotations, AnnotsvParameters, Resources, annotsv
from gwflow_ont_integrated_callset import IntegratedCallset

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    annotsv(
        # AnnotSV reads only the VCF file of the callset, so this example has no other one.
        callset=IntegratedCallset("S1.A3", vcf="integrated.vcf.gz", tbi="integrated.vcf.gz.tbi", findings="findings.json", unanswered="unanswered.bed.gz", unanswered_tbi="unanswered.bed.gz.tbi",
                                  callable="callable.bed.gz", callable_tbi="callable.bed.gz.tbi", genes="genes.tsv"),
        # Three invented genes and two invented regions in the format of the real annotations.
        annotations=Annotations("annotations.tar.gz"),
        parameters=AnnotsvParameters(**profile["annotsv"]),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="annotsv",
    key="S1.A3",
    result_dir="S1/A3/annotsv",
)
