import json
import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_backbone import BackboneCalls, BackboneParameters, Callsets, Reference, backbone
from gwflow_ont_samples import Callset

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    backbone(
        calls=BackboneCalls(
            callsets=Callsets(raw_calls="raw_calls.tsv", **{name: Callset("S1.A3", f"{name}.vcf.gz", f"{name}.vcf.gz.tbi")
                                                           for name in ("deepvariant", "longcalld", "longcalld_sv", "longcalld_mosaic", "consensus")}),
            cnvs="cnvs.json",
        ),
        karyotype="karyotype.json",
        reference=Reference("genome.fa", "genome.fa.fai", tandem_repeats="repeats.bed", par_regions="par.bed"),
        parameters=BackboneParameters.from_profile(profile["parameters"]),
        resources=profile["resources"],
        images=json.loads(os.environ.get("WORKFLOW_IMAGES", "{}")),
    ),
    alias="backbone",
    key="S1.A3",
    result_dir="S1/A3/backbone",
)
