import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_inheritance import CheckParameters, CheckResources, ComparisonParameters, Parent, Person, Reference, Resources, family_check, inheritance
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_samples import AlignedSample, Callset

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
image = os.environ.get("WORKFLOW_SIF")
gwf = Workflow()


def calls(sample, person):
    return IntegratedCallset(
        f"{sample}.A3", vcf=f"{person}/calls.vcf.gz", tbi=f"{person}/calls.vcf.gz.tbi", findings=f"{person}/findings.json", genes=f"{person}/genes.tsv",
        unanswered=f"{person}/unanswered.bed.gz", unanswered_tbi=f"{person}/unanswered.bed.gz.tbi", callable=f"{person}/callable.bed.gz", callable_tbi=f"{person}/callable.bed.gz.tbi")


def reads(sample, person):
    return AlignedSample(f"{sample}.A3", f"{person}/alignment.bam", f"{person}/alignment.bam.bai")


child, mother, father = calls("S1", "child"), calls("S2", "mother"), calls("S3", "father")
check = gwf.task(
    family_check(family="F1", child=child, mother=mother, father=father, parameters=CheckParameters(**profile["check"]), resources=CheckResources(memory="1g", walltime="00:10:00"), image=image),
    alias="family_check", key="F1.A3", result_dir="family_F1/A3/check")
gwf.task(
    inheritance(
        family="F1",
        child=Person(child, reads("S1", "child")),
        mother=Parent(mother, reads("S2", "mother"), secondary_findings=True),
        father=Parent(father, reads("S3", "father"), secondary_findings=False),
        check=check.outputs["check"],
        joint=Callset("F1.A3", "joint.vcf.gz", "joint.vcf.gz.tbi"),
        reference=Reference("genome.fa", "genome.fa.fai", tandem_repeats="repeats.bed", par_regions="par.bed"),
        parameters=ComparisonParameters(**profile["comparison"]),
        resources=Resources(**profile["resources"]),
        image=image,
    ),
    alias="inheritance", key="F1.A3", result_dir="S1/A3/family")
