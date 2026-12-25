import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_samples import Callset
from gwflow_ont_support_tiers import MergedCalls, Resources, TierParameters, support_tiers

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    support_tiers(
        calls=MergedCalls(
            merged=Callset("S1.A3", "merged.vcf.gz", "merged.vcf.gz.tbi"),
            mosaic=Callset("S1.A3", "mosaic.vcf.gz", "mosaic.vcf.gz.tbi"),
            cnvs="cnvs.json",
        ),
        parameters=TierParameters(**profile["tiers"]),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="tiers",
    key="S1.A3",
    result_dir="S1/A3/tiers",
)
