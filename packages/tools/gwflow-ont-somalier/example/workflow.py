import json
import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_samples import AlignedSample, Genotype
from gwflow_ont_somalier import IdentityParameters, IdentitySites, Resources, somalier_identity

here = Path(__file__).parent
profile = tomllib.loads((here / "profile.toml").read_text())
genotype = here / "genotype.json"  # Its path and its checksum, as in a run manifest
gwf = Workflow()
gwf.task(
    somalier_identity(
        alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai"),
        sites=IdentitySites("sites.vcf.gz", "genome.fa", "genome.fa.fai"),
        genotype=Genotype(**json.loads(genotype.read_text())) if genotype.exists() else None,
        parameters=IdentityParameters(**profile["identity"]),
        resources=Resources(memory="1g", walltime="00:10:00"),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="identity",
    key="S1.A3",
    result_dir="S1/A3/identity",
)
