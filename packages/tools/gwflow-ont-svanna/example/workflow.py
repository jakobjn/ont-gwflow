import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_svanna import Database, Ontology, Resources, SimilarityResources, SvannaParameters, svanna, term_similarity

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
image = os.environ.get("WORKFLOW_SIF")
gwf = Workflow()

# Invented symptoms, diseases, and genes in the formats of the published files. A pipeline makes this table once and keeps it with its reference files.
ontology = Ontology(terms="hp.json", diseases="phenotype.hpoa", disease_genes="mim2gene_medgen", gene_names="hgnc_complete_set.txt")
table = gwf.task(term_similarity(ontology=ontology, resources=SimilarityResources(**profile["similarity"]), image=image), alias="svanna_similarity", key="hpo_2026_12_09", result_dir="similarity")

gwf.task(
    svanna(
        # SvAnna needs only the VCF file of the callset, so this example has no other one.
        callset=IntegratedCallset("S1.A3", vcf="integrated.vcf.gz", tbi="integrated.vcf.gz.tbi", findings="findings.json", unanswered="unanswered.bed.gz", unanswered_tbi="unanswered.bed.gz.tbi",
                                  callable="callable.bed.gz", callable_tbi="callable.bed.gz.tbi", genes="genes.tsv"),
        referral="referral.json",
        database=Database("svanna.zip", ontology, table.outputs["table"]),
        parameters=SvannaParameters(**profile["svanna"]),
        resources=Resources(**profile["resources"]),
        image=image,
    ),
    alias="svanna",
    key="S1.A3",
    result_dir="S1/A3/svanna",
)
