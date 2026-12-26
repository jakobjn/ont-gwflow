"""One Task for each sample of samples.json, whose callset is in a directory with its name."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_annotsv import Annotations, AnnotsvParameters, Resources, annotsv
from gwflow_ont_integrated_callset import IntegratedCallset

gwf = Workflow()
for sample, annotations in json.loads(Path("samples.json").read_text()).items():
    unused = ("tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes")
    gwf.task(annotsv(callset=IntegratedCallset(f"{sample}.A3", vcf=f"{sample}/integrated.vcf.gz", **dict.fromkeys(unused, "unused")), annotations=Annotations(annotations),
                     parameters=AnnotsvParameters(genes="RefSeq", benign_share=0.01), resources=Resources(memory="1g"), image=os.environ["WORKFLOW_SIF"]), alias="annotsv", key=sample, result_dir=sample)
