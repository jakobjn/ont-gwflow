"""One Task for each sample of samples.json, whose callset is in a directory with its name."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_vep import Genome, Resources, VepParameters, vep

gwf = Workflow()
for sample in json.loads(Path("samples.json").read_text()):
    unused = ("tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes")
    gwf.task(vep(callset=IntegratedCallset(f"{sample}.A3", vcf=f"{sample}/integrated.vcf.gz", **dict.fromkeys(unused, "unused")), genome=Genome("genome.fa", "genome.fa.fai", "genes.gff3.gz"),
                 parameters=VepParameters(distance=200), resources=Resources(cores=2, memory="2g"), image=os.environ["WORKFLOW_SIF"]), alias="vep", key=sample, result_dir=sample)
