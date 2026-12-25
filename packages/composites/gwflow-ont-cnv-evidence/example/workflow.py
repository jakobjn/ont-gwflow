import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_cnv_evidence import CnvParameters, CnvReferences, cnv_evidence
from gwflow_ont_samples import AlignedSample, Callset

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow(defaults={"walltime": "00:10:00"})
gwf.task(
    cnv_evidence(
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        karyotype="karyotype.json",
        references=CnvReferences("genome.fa", "genome.fa.fai", qdnaseq_bins="bins.rda", par_regions="par.bed"),
        small_variants=Callset("S1.A3", "small_variants.vcf.gz", "small_variants.vcf.gz.tbi"),
        parameters=CnvParameters.from_profile(profile["cnv"]),
        resources=profile["resources"],
        images=profile.get("images"),
    ),
    alias="cnv",
    key="S1.A3",
    result_dir="S1/A3/cnv",
)
