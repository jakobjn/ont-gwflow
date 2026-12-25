import json
import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_samples import AlignedSample, Callset
from gwflow_ont_sv_evidence import SvParameters, SvReferences, sv_evidence

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    sv_evidence(
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        longcalld=Callset("S1.A3", "longcalld.vcf.gz", "longcalld.vcf.gz.tbi"),
        karyotype="karyotype.json",
        references=SvReferences("genome.fa", "genome.fa.fai", tandem_repeats="repeats.bed", graph="graph.gfa.gz", par_regions="par.bed"),
        parameters=SvParameters.from_profile(profile["parameters"]),
        resources=profile["resources"],
        images=json.loads(os.environ.get("WORKFLOW_IMAGES", "{}")),
    ),
    alias="sv_evidence",
    key="S1.A3",
    result_dir="S1/A3/sv",
)
