import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_samples import Callset
from gwflow_ont_support_tiers import MergedCalls, Resources, TierParameters, support_tiers

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
calls = MergedCalls(
    merged=Callset("S1.A3", "merged.vcf.gz", "merged.vcf.gz.tbi"),
    mosaic=Callset("S1.A3", "mosaic.vcf.gz", "mosaic.vcf.gz.tbi"),
    cnvs="cnvs.json",
)
# First without the graph. gwflow-ont-graph-genotype then answers about the calls that do not pass, and the tiers are given again.
for alias, answers in (("tiers", None), ("resolved", "answers.tsv")):
    gwf.task(
        support_tiers(
            calls=calls,
            graph_answers=answers,
            parameters=TierParameters(**profile["tiers"]),
            resources=Resources(**profile["resources"]),
            image=os.environ.get("WORKFLOW_SIF"),
        ),
        alias=alias,
        key="S1.A3",
        result_dir=f"S1/A3/{alias}",
    )
