import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_aardvark import Callsets, MergeParameters, Reference, Resources, merge_callsets
from gwflow_ont_samples import Callset

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    merge_callsets(
        callsets=Callsets(raw_calls="raw_calls.tsv", **{name: Callset("S1.A3", f"{name}.vcf.gz", f"{name}.vcf.gz.tbi")
                                                       for name in ("deepvariant", "longcalld", "longcalld_sv", "longcalld_mosaic", "consensus")}),
        reference=Reference("genome.fa", "genome.fa.fai", tandem_repeats="repeats.bed", par_regions="par.bed"),
        karyotype="karyotype.json",
        parameters=MergeParameters(**profile["merge"]),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="merge",
    key="S1.A3",
    result_dir="S1/A3/merge",
)
