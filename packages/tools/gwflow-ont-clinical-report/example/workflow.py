"""Prepare the review of one sample, and write its report once signed.json exists."""

import hashlib
import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_clinical_report import (
    Acceptance, Release, ReportParameters, Resources, ReviewedCallset, SignedReview, clinical_report, unsigned_review,
)
from gwflow_ont_samples import Run

here = Path(__file__).resolve().parent
profile = tomllib.loads((here / "profile.toml").read_text())
settings = {"resources": Resources(**profile["resources"]), "image": os.environ.get("WORKFLOW_SIF")}
release = Release(**profile["release"])
run = Run("R1", "e4994c62-93f9-439a-bc8f-d20c95a137a5", "MinKNOW 25.09.16", "dna_r10.4.1_e8.2_400bps_sup@v5.2.0",
          "dna_r10.4.1_e8.2_400bps_sup@v5.2.0_5mCG_5hmCG@v2", ())
gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
review = gwf.task(
    unsigned_review(sample="S1", runs={"R1": "0" * 64}, release=release, results={"align/verdict": "verdict.json", "integration/vcf": "calls.vcf.gz"},
                    verdicts=["align/verdict"], **settings),
    alias="review", key="S1", result_dir="S1/review",
)
signed = here / "signed.json"
if signed.exists():
    acceptance = Acceptance(**profile["acceptance"]) if "acceptance" in profile else None
    gwf.task(
        clinical_report(
            review=SignedReview(signed, hashlib.sha256(signed.read_bytes()).hexdigest(), sample_id="LAB-1", runs=[run]),
            unsigned=review.outputs["unsigned"], verdicts={"align/verdict": "verdict.json"},
            callsets={"integration/vcf": ReviewedCallset("calls.vcf.gz", "Variants of chr20")},
            parameters=ReportParameters(release, acceptance, not_assessed=profile["not_assessed"], provisional=profile["provisional"]), **settings),
        alias="report", key="S1", result_dir="S1/report",
    )
