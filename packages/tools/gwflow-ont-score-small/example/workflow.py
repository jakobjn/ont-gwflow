import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_samples import Callset
from gwflow_ont_score_small import GenomeReference, PreparedCallset, Resources, Scored, SizeLimit, happy_scores, phase_errors, prepared_callset, vcfdist_scores
from gwflow_ont_scores import Origin, SequencedRun, TruthSet

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
shared = {
    "reference": GenomeReference("genome.fa", "genome.fa.fai"),
    "parameters": SizeLimit(**profile["size"]),
    "resources": Resources(**profile["resources"]),
    "image": os.environ.get("WORKFLOW_SIF"),
}
truth = TruthSet("HG001", "an invented truth", vcf="truth.vcf.gz", tbi="truth.vcf.gz.tbi", regions="regions.bed")
# In a benchmark campaign, the science profile and the read groups say all of this.
origin = Origin(depth=30, seed=1, runs=[SequencedRun("invented", "invented", "invented")], pipeline="invented", science_profile_sha256="0" * 64, campaign_sha256="1" * 64)
gwf = Workflow()


def prepared(callset, role, **options):
    task = gwf.task(prepared_callset(callset=callset, role=role, **options, **shared), alias=role, key=callset.key, result_dir=f"{callset.key}/{role}")
    return PreparedCallset(*(task.outputs[name] for name in ("vcf", "tbi", "counts")))


scored = Scored(
    "HG001.example", truth=truth, origin=origin,
    prepared_truth=prepared(Callset("HG001", truth.vcf, truth.tbi), "truth"),
    calls=prepared(Callset("HG001.example", "calls.vcf.gz", "calls.vcf.gz.tbi"), "calls", filters=tuple(profile["calls"]["filters"])),
    strata={name: f"{name}.bed" for name in ("edge", "nothing", "outside")},
)
for name, scores in (("happy", happy_scores), ("vcfdist", vcfdist_scores), ("phase_errors", phase_errors)):
    gwf.task(scores(scored=scored, **shared), alias=name, key=scored.callset, result_dir=f"HG001/{name}")
