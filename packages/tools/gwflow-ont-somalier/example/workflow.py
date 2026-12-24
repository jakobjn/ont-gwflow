import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_samples import AlignedSample
from gwflow_ont_somalier import IdentityParameters, IdentitySites, Resources, somalier_identity

here = Path(__file__).parent
profile = tomllib.loads((here / "profile.toml").read_text())
gwf = Workflow()
gwf.task(
    somalier_identity(
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        sites=IdentitySites("sites.vcf.gz", "genome.fa", "genome.fa.fai"),
        genotype="genotype.vcf" if (here / "genotype.vcf").exists() else None,
        parameters=IdentityParameters(**profile["identity"]),
        resources=Resources(memory="1g", walltime="00:10:00"),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="identity",
    key="S1.A3",
    result_dir="S1/A3/identity",
)
