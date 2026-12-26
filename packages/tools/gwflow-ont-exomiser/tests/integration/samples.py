"""One Task for each sample of samples.json, whose callset and referral are in a directory with its name."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_exomiser import Data, ExomiserParameters, Resources, exomiser
from gwflow_ont_integrated_callset import IntegratedCallset

gwf = Workflow()
unused = dict.fromkeys(("tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes"), "unused")
parameters = ExomiserParameters(dominant_share=0.001, homozygous_share=0.001, compound_share=0.02, mitochondrial_share=0.002, min_gene_score=0.501, predictors=["MVP"])
for sample, (genome, phenotype) in json.loads(Path("samples.json").read_text()).items():
    gwf.task(exomiser(callset=IntegratedCallset(f"{sample}.A3", vcf=f"{sample}/integrated.vcf.gz", **unused), referral=f"{sample}/referral.json", data=Data(genome, phenotype), parameters=parameters,
                      resources=Resources(cores=1, memory="1g"), image=os.environ["WORKFLOW_SIF"]), alias="exomiser", key=sample, result_dir=sample)
