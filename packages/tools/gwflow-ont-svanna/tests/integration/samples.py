"""The similarity table, and one Task for each sample of samples.json, whose callset and referral are in a directory with its name."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_svanna import Database, Ontology, Resources, SimilarityResources, SvannaParameters, svanna, term_similarity

gwf = Workflow()
image = os.environ["WORKFLOW_SIF"]
ontology = Ontology(terms="hp.json", diseases="phenotype.hpoa", disease_genes="mim2gene_medgen", gene_names="hgnc.txt")
table = gwf.task(term_similarity(ontology=ontology, resources=SimilarityResources(memory="1g"), image=image), alias="similarity", key="2026", result_dir="similarity")
similarity = "other_table.csv.gz" if Path("other_table.csv.gz").exists() else table.outputs["table"]
unused = dict.fromkeys(("tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes"), "unused")
for sample, archive in json.loads(Path("samples.json").read_text()).items():
    gwf.task(svanna(callset=IntegratedCallset(f"{sample}.A3", vcf=f"{sample}/integrated.vcf.gz", **unused), referral=f"{sample}/referral.json", database=Database(archive, ontology, similarity),
                    parameters=SvannaParameters(frequent_share=0.01, min_overlap=0.8), resources=Resources(memory="1g"), image=image), alias="svanna", key=sample, result_dir=sample)
