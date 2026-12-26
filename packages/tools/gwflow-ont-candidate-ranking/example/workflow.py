import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_annotation_result import AnnotationFiles
from gwflow_ont_candidate_ranking import Annotations, Database, GeneKnowledge, RankingParameters, Resources, candidate_ranking
from gwflow_ont_integrated_callset import IntegratedCallset

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
gwf.task(
    candidate_ranking(
        annotations=Annotations(
            callset=IntegratedCallset("S1.A3", vcf="integrated.vcf.gz", tbi="integrated.vcf.gz.tbi", findings="findings.json", unanswered="unanswered.bed.gz", unanswered_tbi="unanswered.bed.gz.tbi",
                                      callable="callable.bed.gz", callable_tbi="callable.bed.gz.tbi", genes="genes.tsv"),
            tools={
                **{name: AnnotationFiles(f"annotations/{name}.json", f"annotations/{name}.jsonl.gz") for name in ("vep", "known_variants")},
                **dict.fromkeys(("annotsv", "exomiser", "svanna"), "It is not part of this example."),
            },
        ),
        referral="referral.json",
        knowledge=GeneKnowledge(hpo_terms="hp.obo", hpo_genes="phenotype_to_genes.txt", gene_panels="gene_panels.tsv"),
        databases=[Database("colorsdb_small_vcf", "known_variants", "v1.2.0"), Database("gnomad_small_vcf", "known_variants"), Database("gene_panels", "candidate_ranking", "1")],
        parameters=RankingParameters(**profile["ranking"]),
        resources=Resources(**profile["resources"]),
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="ranking",
    key="S1.A3",
    result_dir="S1/A3/ranking",
)
