"""Compare the child of family.json with its parents."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_inheritance import ComparisonParameters, NotCompared, Parent, Person, Reference, Resources, inheritance
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_samples import AlignedSample, Callset

given = json.loads(Path("family.json").read_text())
gwf = Workflow()
SAMPLES = {"child": "S1.A3", "mother": "S2.A3", "father": "S3.A3"}
FILES = {"vcf": "calls.vcf.gz", "tbi": "calls.vcf.gz.tbi", "findings": "findings.json", "unanswered": "unanswered.bed.gz", "unanswered_tbi": "unanswered.bed.gz.tbi",
         "callable": "callable.bed.gz", "callable_tbi": "callable.bed.gz.tbi", "genes": "unused"}


def files(person):
    return IntegratedCallset(SAMPLES[person], **{name: f"{person}/{file}" for name, file in FILES.items()}), AlignedSample(SAMPLES[person], f"{person}/alignment.bam", f"{person}/alignment.bam.bai")


for name, case in given["cases"].items():
    parents = {role: NotCompared(says) if isinstance(says, str) else Parent(*files(role), secondary_findings=says) for role, says in case["parents"].items()}
    compared = any(isinstance(parent, Parent) for parent in parents.values())
    gwf.task(
        inheritance(family="F1", child=Person(*files("child")), **parents, check=f"{name}.check.json" if compared else None,
                    joint=Callset("F1.A3", "joint.vcf.gz", "joint.vcf.gz.tbi") if case["joint"] else None,
                    reference=Reference("genome.fa", "genome.fa.fai", "repeats.bed", "par.bed"), parameters=ComparisonParameters(**given["parameters"]),
                    resources=Resources(cores=2, memory="2g"), image=os.environ["WORKFLOW_SIF"]),
        alias="inheritance", key=name, result_dir=name)
