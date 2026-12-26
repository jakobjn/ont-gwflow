import json
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_annotation import AnnotationParameters, AnnotationReferences, annotation
from gwflow_ont_integrated_callset import IntegratedCallset

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
# The files by their names in a reference bundle, and what the bundle says about them
references = json.loads(Path(__file__).with_name("references.json").read_text())
gwf = Workflow(defaults={"walltime": "00:10:00"})
gwf.task(
    annotation(
        # The annotation reads three files of the callset, so this example does not have the others.
        callset=IntegratedCallset("S1.A3", vcf="integrated.vcf.gz", tbi="integrated.vcf.gz.tbi", findings="findings.json", unanswered="unanswered.bed.gz", unanswered_tbi="unanswered.bed.gz.tbi",
                                  callable="callable.bed.gz", callable_tbi="callable.bed.gz.tbi", genes="genes.tsv"),
        referral="referral.json",
        references=AnnotationReferences(**references),
        parameters=AnnotationParameters.from_profile(profile["annotation"]),
        resources=profile["resources"],
        images=profile.get("images"),
    ),
    alias="annotation",
    key="S1.A3",
    result_dir="S1/A3/annotation",
)
