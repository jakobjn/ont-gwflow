import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_longphase import Annotation, HaplotagResources, PhaseParameters, PhaseResources, Reference, longphase_haplotag, longphase_phase
from gwflow_ont_samples import AlignedSample, Callset

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
image = os.environ.get("WORKFLOW_SIF")
alignment = AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai")
reference = Reference("genome.fa", "genome.fa.fai")
gwf = Workflow()
phased = gwf.task(
    longphase_phase(
        callset=Callset("S1.A3", "calls.vcf.gz", "calls.vcf.gz.tbi"),
        alignment=alignment,
        karyotype="karyotype.json",
        reference=reference,
        annotation=Annotation("genes.gff3.gz", "par.bed"),
        parameters=PhaseParameters(**profile["phase"]),
        resources=PhaseResources(**profile["resources"]["phase"]),
        image=image,
    ),
    alias="phase", key="S1.A3", result_dir="S1/A3/phase",
)
gwf.task(
    longphase_haplotag(
        callset=Callset("S1.A3", phased.outputs["vcf"], phased.outputs["tbi"]),
        alignment=alignment,
        reference=reference,
        resources=HaplotagResources(**profile["resources"]["haplotag"]),
        image=image,
    ),
    alias="haplotag", key="S1.A3", result_dir="S1/A3/haplotag",
)
