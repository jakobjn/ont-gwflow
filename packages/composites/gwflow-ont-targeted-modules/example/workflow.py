import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_samples import AlignedSample, Callset
from gwflow_ont_targeted_modules import ModuleParameters, ModuleReferences, targeted_modules

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow(defaults={"walltime": "00:10:00"})
gwf.task(
    targeted_modules(
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        untagged_alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),  # The invented reads have no haplotypes.
        callset=Callset("S1.A3", "calls.vcf.gz", "calls.vcf.gz.tbi"),
        karyotype="karyotype.json",
        cnvs="cnvs.json",
        contigs={"chr1": 2_000_000, "chr2": 2_000_000, "chrM": 16_569},
        references=ModuleReferences("genome.fa", "genome.fa.fai", mitoscope_fasta="MT.fasta", mitoscope_kmers_pre="MT.kmc_pre", mitoscope_kmers_suf="MT.kmc_suf"),
        parameters=ModuleParameters.from_profile(profile["modules"]),
        resources=profile["resources"],
        images=profile.get("images"),
    ),
    alias="modules",
    key="S1.A3",
    result_dir="S1/A3/modules",
)
