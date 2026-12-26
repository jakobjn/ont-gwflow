"""Compare the arms of campaigns that have finished. Their scores are read from their run directories."""

import tomllib
from collections import Counter
from pathlib import Path

from gwflow_ont_arm_comparison import ArmScores, BootstrapParameters, CpuHours, Criteria, Resources, arm_comparison
from gwflow_ont_reference_fetch import load_bundle

from .arms import ARM_LIMITATIONS, PRODUCTION_ARM
from .campaign import CampaignError, load_campaign
from .scoring import has_large_truth

LARGE_SCORERS = "truvari", "overlap"
# The file of each scorer that says where every variant is.
PLACES = {"happy": "annotated.vcf.gz", "vcfdist": "annotated.vcf.gz"} | dict.fromkeys(LARGE_SCORERS, "events.tsv.gz")


def register_comparison(workflow, directories, *, criteria, resources, image=None):
    """Register the Task that compares the arms of the campaigns in `directories`, which are their run directories.

    `criteria` is the path of the document in which the laboratory fixed the margins.
    """
    criteria = Criteria.load(criteria)
    wanted = [(score["stage"], score["scorer"]) for score in criteria.document["scores"]]
    if unknown := sorted({scorer for _, scorer in wanted} - PLACES.keys()):
        raise ValueError(f"The comparison cannot read {', '.join(unknown)}. It reads {', '.join(PLACES)}.")
    campaigns = {Path(directory).resolve(): load_campaign(Path(directory, "campaign.json")) for directory in directories}
    check_campaigns(campaigns.values())
    bundles, scores = [], []
    for directory, campaign in campaigns.items():
        site = tomllib.loads((directory / "site.toml").read_text())
        bundles.append(load_bundle(directory / site["reference"]["bundle"], checksums=False))
        scores += campaign_scores(directory / site["workflow"].get("results_root", "results"), campaign, bundles[-1], wanted)
    if len(releases := {bundle.release for bundle in bundles}) > 1:
        raise CampaignError([f"The campaigns have different reference bundles: {', '.join(sorted(releases))}"])
    workflow.task(
        arm_comparison(scores=scores, fai=bundles[0].path("fai"), production_arm=PRODUCTION_ARM, criteria=criteria, parameters=BootstrapParameters(),
                       cpu_hours=campaign_hours(campaigns), limitations=ARM_LIMITATIONS, resources=Resources(**resources), image=image),
        alias="arm_comparison", key="arms", result_dir="comparison")


def check_campaigns(campaigns):
    """A genome counts once, and all genomes have the same depth, because the difference between the arms can depend on it."""
    problems = [f"{genome} is in more than one campaign" for genome, count in Counter(genome.key for campaign in campaigns for genome in campaign.genomes).items() if count > 1]
    if len(depths := sorted({campaign.depth for campaign in campaigns})) > 1:
        problems.append(f"The campaigns have different depths: {', '.join(map(str, depths))}")
    if problems:
        raise CampaignError(problems)


def campaign_scores(results, campaign, bundle, wanted):
    """The scores of every genome and arm that the criteria name. A genome without a truth of the large variants has no scores for them."""
    scores, missing = [], []
    for genome in campaign.genomes:
        for arm in campaign.arms:
            for stage, scorer in wanted:
                if scorer in LARGE_SCORERS and not has_large_truth(bundle, genome.key):
                    continue
                directory = results / genome.key / arm / "scores" / stage / scorer
                files = [directory / "scores.json", directory / PLACES[scorer]]
                missing += [f"{path} is missing. Has the campaign finished?" for path in files if not path.exists()]
                scores.append(ArmScores(genome.key, arm, stage, scorer, *files))
    if missing:
        raise CampaignError(missing)
    return scores


def campaign_hours(directories):
    """The files that `gwflow-ont-benchmark cpu-hours` wrote, or None if there are none."""
    files = [directory / "cpu-hours.json" for directory in directories]
    if missing := [str(path.parent) for path in files if not path.exists()]:
        if len(missing) < len(files):
            raise CampaignError([f"{', '.join(missing)} has no cpu-hours.json, but another campaign has it"])
        return None
    return CpuHours.load(files)
