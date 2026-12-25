import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_score_svs import (
    Benchmark, DepthCalls, GenomeReference, OverlapParameters, Resources, TruvariParameters, VariantCalls, overlap_scores, truvari_scores)
from gwflow_ont_scores import TruthSet

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())


def benchmark(truth):
    return Benchmark(TruthSet("HG002", "an invented truth", vcf=f"{truth}.vcf.gz", tbi=f"{truth}.vcf.gz.tbi", regions="regions.bed"),
                     strata={name: f"{name}.bed" for name in ("repeats", "edge", "nothing")})


shared = {
    "reference": GenomeReference("genome.fa", "genome.fa.fai"),
    "resources": Resources(**profile["resources"]),
    "image": os.environ.get("WORKFLOW_SIF"),
}
calls = VariantCalls("HG002.example", "calls.vcf.gz", tuple(profile["calls"]["filters"]))
gwf = Workflow()
gwf.task(truvari_scores(calls=calls, benchmark=benchmark("truth"), parameters=TruvariParameters(**profile["truvari"]), **shared),
         alias="truvari", key="HG002.example", result_dir="HG002/truvari")
for calls in (
    VariantCalls("HG002.large", "large_calls.vcf.gz"),
    DepthCalls("HG002.qdnaseq", "cnvs.json", caller="qdnaseq"),
    DepthCalls("HG002.read_depth", "cnvs.json"),
):
    gwf.task(overlap_scores(calls=calls, benchmark=benchmark("large_truth"), parameters=OverlapParameters(**profile["overlap"]), **shared),
             alias="overlap", key=calls.callset, result_dir=f"HG002/overlap_{calls.callset.removeprefix('HG002.')}")
