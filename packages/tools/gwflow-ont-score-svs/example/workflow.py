import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_score_svs import (
    Benchmark, DepthCalls, GenomeReference, OverlapParameters, Resources, TruvariParameters, VariantCalls, overlap_scores, truvari_scores)
from gwflow_ont_scores import Origin, SequencedRun, TruthSet

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())


def benchmark(truth):
    return Benchmark(TruthSet("HG002", "an invented truth", vcf=f"{truth}.vcf.gz", tbi=f"{truth}.vcf.gz.tbi", regions="regions.bed"),
                     strata={name: f"{name}.bed" for name in ("repeats", "edge", "nothing")})


shared = {
    "reference": GenomeReference("genome.fa", "genome.fa.fai"),
    "resources": Resources(**profile["resources"]),
    "image": os.environ.get("WORKFLOW_SIF"),
}
# In a benchmark campaign, the science profile and the read groups say all of this.
origin = Origin(depth=30, seed=1, runs=[SequencedRun("invented", "invented", "invented")], pipeline="invented", science_profile_sha256="0" * 64, campaign_sha256="1" * 64)
calls = VariantCalls("HG002.example", "calls.vcf.gz", origin, tuple(profile["calls"]["filters"]))
gwf = Workflow()
gwf.task(truvari_scores(calls=calls, benchmark=benchmark("truth"), parameters=TruvariParameters(**profile["truvari"]), **shared),
         alias="truvari", key="HG002.example", result_dir="HG002/truvari")
for calls in (
    VariantCalls("HG002.large", "large_calls.vcf.gz", origin),
    DepthCalls("HG002.qdnaseq", "cnvs.json", origin, caller="qdnaseq"),
    DepthCalls("HG002.read_depth", "cnvs.json", origin),
):
    gwf.task(overlap_scores(calls=calls, benchmark=benchmark("large_truth"), parameters=OverlapParameters(**profile["overlap"]), **shared),
             alias="overlap", key=calls.callset, result_dir=f"HG002/overlap_{calls.callset.removeprefix('HG002.')}")
