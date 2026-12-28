"""Write the review page of one invented sample, and its report once signed.json exists."""

import hashlib
import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_clinical_report import Acceptance, Genome, PageLimits, Release, ReportParameters, Resources, ReviewParameters, SignedReview, clinical_report, review_bundle
from gwflow_ont_samples import Run

here = Path(__file__).resolve().parent
profile = tomllib.loads((here / "profile.toml").read_text())
settings = {"resources": Resources(**profile["resources"]), "image": os.environ.get("WORKFLOW_SIF")}
release = Release(**profile["release"])
# TOML has no null. The SNP scores in the example have no lower or upper limit on length.
for entry in profile.get("acceptance", {}).get("classes", []):
    if entry.get("scope"):
        entry["scope"] = {"shortest": None, "longest": None} | entry["scope"]
acceptance = Acceptance(**profile["acceptance"]) if "acceptance" in profile else None
run = Run("R1", "e4994c62-93f9-439a-bc8f-d20c95a137a5", "MinKNOW 25.09.16", "dna_r10.4.1_e8.2_400bps_sup@v5.2.0", "dna_r10.4.1_e8.2_400bps_sup@v5.2.0_5mCG_5hmCG@v2", ())
# Every result has the name of its stage and output. The reviewers sign for all of them.
results = {
    "align/verdict": "sample/align/verdict.json", "calls/verdict": "sample/calls/verdict.json", "backbone/verdict": "sample/backbone/verdict.json",
    "haplotag/bam": "sample/haplotag/alignment.bam", "haplotag/bai": "sample/haplotag/alignment.bam.bai",
    "integration/findings": "sample/integration/findings.json", "integration/genes": "sample/integration/genes.tsv", "integration/unanswered": "sample/integration/unanswered.bed.gz",
    "annotation/candidates": "sample/annotation/candidates.jsonl", "annotation/ranking": "sample/annotation/ranking.json",
    "annotation/variants": "sample/annotation/annotated.vcf.gz", "annotation/variants_tbi": "sample/annotation/annotated.vcf.gz.tbi",
    "align/versions": "sample/align/versions.json", "calls/deepvariant_versions": "sample/calls/deepvariant_versions.json", "integration/versions": "sample/integration/versions.json",
}
verdicts = [name for name in results if name.endswith("/verdict")]

gwf = Workflow()
review = gwf.task(
    review_bundle(
        sample="S1", runs={"R1": "0" * 64}, results=results, verdicts=verdicts, referral="referral.json",
        genome=Genome("reference/genome.fa", "reference/genome.fa.fai", "reference/genes.gff3.gz"),
        parameters=ReviewParameters(release, PageLimits(**profile["page"]), titles=profile["titles"], acceptance=acceptance), **settings),
    alias="review", key="S1", result_dir="S1/review",
)
signed = here / "signed.json"
if signed.exists():
    # In production, gwflow-ont-production also checks the record against the results before it plans the report.
    gwf.task(
        clinical_report(
            review=SignedReview(signed, hashlib.sha256(signed.read_bytes()).hexdigest(), sample_id="LAB-1", runs=[run]),
            unsigned=review.outputs["unsigned"], facts=review.outputs["facts"], results=results, verdicts=verdicts,
            parameters=ReportParameters(release, acceptance, provisional=profile["provisional"]), **settings),
        alias="report", key="S1", result_dir="S1/report",
    )
