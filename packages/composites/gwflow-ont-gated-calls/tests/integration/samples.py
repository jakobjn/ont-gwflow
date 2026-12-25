"""A workflow entry file with the gated calls of each sample of samples.json. `use` stands for a later Task that needs a callset."""

import json
import tomllib
from pathlib import Path

from gwflow import Task, Workflow, shell, task_template
from gwflow_ont_cnv_evidence import CnvParameters, CnvReferences
from gwflow_ont_deepvariant import CallingReference, DeepVariantParameters
from gwflow_ont_gated_calls import CallerParameters, CallReferences, GateParameters, gated_calls
from gwflow_ont_longcalld import CallParameters, Reference
from gwflow_ont_samples import AlignedSample
from gwflow_ont_sv_evidence import SvParameters, SvReferences

here = Path(__file__).parent
profile = tomllib.loads((here / "profile.toml").read_text())
fasta, fai, par = "genome.fa", "genome.fa.fai", "par.bed"
references = CallReferences(
    deepvariant=CallingReference.from_index(fasta, here / fai, par), longcalld=Reference(fasta, fai),
    sv=SvReferences(fasta, fai, tandem_repeats="repeats.bed", graph="graph.gfa", par_regions=par), cnv=CnvReferences(fasta, fai, par_regions=par))
callers = CallerParameters(
    deepvariant=DeepVariantParameters(**profile["deepvariant"]), longcalld=CallParameters(**profile["longcalld"]),
    sv=SvParameters.from_profile(profile["sv"]), cnv=CnvParameters.from_profile(profile["cnv"]))


@task_template
def use(vcf):
    task = Task(inputs=[vcf])
    target = task.target("use", inputs=[vcf], outputs=["used.txt"])
    target << shell("wc -c < {vcf} > used.txt", vcf=vcf)
    task.retain("used", source=target.output("used.txt"), path="used.txt")
    return task


gwf = Workflow(defaults={"cores": 1, "memory": "200m", "walltime": "00:05:00"})
for key in json.loads((here / "samples.json").read_text()):
    called = gwf.task(
        gated_calls(sample=key, alignment=AlignedSample(f"{key}.A3", f"{key}/a.bam", f"{key}/a.bam.bai"), karyotype=f"{key}/karyotype.json",
                    references=references, callers=callers, parameters=GateParameters(**profile["gate"]), resources=profile["resources"],
                    images=json.loads((here / "images.json").read_text())),
        alias="calls", key=f"{key}.A3", result_dir=f"{key}/A3",
    )
    gwf.task(use(called.outputs["deepvariant_vcf"]), alias="use", key=key, result_dir=f"{key}/use")
