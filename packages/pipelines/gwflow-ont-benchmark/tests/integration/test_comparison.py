"""Compare the arms of campaigns that have finished. The results of these campaigns are invented. test_benchmark.py compares real ones."""

import json
import os
import re
import runpy
import shutil

import pytest
from workspace import ROOT

EXAMPLE = ROOT / "packages/pipelines/gwflow-ont-benchmark/example/comparison"
COMPARISON = ROOT / "packages/tools/gwflow-ont-arm-comparison/example"
MADE = runpy.run_path(COMPARISON / "make_scores.py")
TINY = ROOT / "fixtures/reference/bundles/tiny_1/bundle.json"
STRATA = sorted(set(re.findall(r'"benchmark_stratum_(\w+)"', (ROOT / "packages/pipelines/gwflow-ont-reference/definitions/GRCh38_GIABv3.json").read_text())))
SIZES = {"50-99": (50, 99), "100-999": (100, 999), "1000-9999": (1000, 9999), "10000-99999": (10_000, 99_999), "100000+": (100_000, 10 ** 9)}
CAMPAIGN = {"schema_version": 2, "purpose": "fit", "depth": 30, "seed": 1, "arms": ["A1", "A3"]}
RUN = {"key": "R1", "run_id": "R1", "path": "/HG.bam", "checksum": f"md5:{'0' * 32}",
       "basecall_model": "dna_r10.4.1_e8.2_400bps_sup@v5.0.0", "modified_base_model": "dna_r10.4.1_e8.2_400bps_sup@v5.0.0_5mC_5hmC@v2.0.1"}


def write_campaign(directory, genome, large=False, index=None, **changed):
    """The run directory of a finished campaign with one genome. Its results are in `out`, and its bundle has a truth of the large variants of HG002.

    `index` is the checksum of another FASTA index in the bundle.
    """
    bundle = json.loads(TINY.read_text())
    for file in bundle["files"].values():
        file["path"] = os.path.relpath(TINY.parent / file["path"], directory)
    bundle["files"]["benchmark_HG002_sv_vcf"] = bundle["files"]["fasta"]
    if index:
        bundle["files"]["fai"]["sha256"] = index
    # Chr20 of the tiny reference has two windows. These scores have variants in none of their strata.
    small = [event for result in ("found", "true") for event in MADE["places"](result, range(2), 5, chromosome="chr20")]
    campaign = CAMPAIGN | {"genomes": [{"key": genome, "runs": [RUN]}]} | changed
    files = {"bundle.json": json.dumps(bundle), "campaign.json": json.dumps(campaign),
             "site.toml": '[workflow]\nresults_root = "out"\n\n[reference]\nbundle = "bundle.json"\n'}
    for arm in ("A1", "A3"):
        for stage in ("resolve_pass", "tiers_pass"):
            made = MADE["scores"](f"{genome}/{arm}/{stage}/happy", small, strata=STRATA, types=("SNP", "INDEL"))
            if large:
                made |= MADE["scores"](f"{genome}/{arm}/{stage}/truvari", [], strata=STRATA, types=("DEL", "INS"), sizes=SIZES)
            for name, content in made.items():
                _, _, _, _, scorer, file = name.split("/")
                file = file.replace("places.gz", {"happy": "annotated.vcf.gz", "truvari": "events.tsv.gz"}[scorer])
                files[f"out/{genome}/{arm}/scores/{stage}/{scorer}/{file}"] = content
    for name, content in files.items():
        path = directory / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content if isinstance(content, bytes) else content.encode())


@pytest.fixture
def start(run_directory, runtime_image, tmp_path):
    """Start a comparison of the campaigns in `tmp_path`. The laboratory gave a margin to the SNPs and the deletions of all regions."""
    def start():
        criteria = json.loads((EXAMPLE / "criteria.json").read_text())
        for score in criteria["scores"][:2]:
            score["margins"][0].update(recall=0.01, precision=0.01)
        directories = sorted(str(path.parent) for path in tmp_path.glob("*/campaign.json"))
        site = re.sub(r"(?m)^campaigns = .*$", f"campaigns = {json.dumps(directories)}", (EXAMPLE / "site.toml").read_text()).replace('"4g"', '"1g"')
        site += f'\n[images]\narm_comparison = "{runtime_image("gwflow-ont-arm-comparison")}"\n'
        return run_directory(EXAMPLE, files={"criteria.json": criteria, "site.toml": site})
    return start


def test_the_campaigns_of_several_genomes_are_compared_together(start, tmp_path):
    write_campaign(tmp_path / "one", "HG001")
    write_campaign(tmp_path / "two", "HG002", large=True)
    hours = json.loads((COMPARISON / "cpu-hours.json").read_text())
    for name, genome in (("one", "HG001"), ("two", "HG002")):
        (tmp_path / name / "cpu-hours.json").write_text(json.dumps(hours | {"rows": [row for row in hours["rows"] if row["genome"] == genome]}))
    run = start()
    run.run()
    run.wait()
    found, = json.loads((run.results / "comparison/comparison.json").read_text())["contrasts"]
    lines = {(line["stage"], line["scorer"], line["stratum"], line["type"], line["size"]): line for line in found["lines"] if line["metric"] == "recall"}
    # Two genomes have ten variants each. HG001 has no truth of the large ones.
    assert (lines["resolve_pass", "happy", "all", "SNP", "all"]["first"]["total"], found["deciding"]) == (20, 4)
    assert {tuple(line["by_genome"]) for key, line in lines.items() if key[1] == "truvari"} == {("HG002",)}
    assert found["cpu_hours"]["A1"]["alignment"]["jobs"] == 12
    page = (run.results / "comparison/comparison.html").read_text()
    assert "the graph that A1 aligns to" in page and "does not look at the phase" in page


@pytest.mark.parametrize("change, reason", [
    (lambda path: shutil.rmtree(path / "out/HG002/A1/scores/resolve_pass/truvari"), "HG002/A1/scores/resolve_pass/truvari/scores.json is missing. Has the campaign finished?"),
    # The invented bundle has no such truth for HG004.
    (lambda path: write_campaign(path.with_name("other"), "HG004", depth=20), "The campaigns have different depths: 20, 30"),
    # The bundle has the same name, but somebody built it again with another file.
    (lambda path: write_campaign(path.with_name("other"), "HG001", index="0" * 64), "The campaigns all name the reference bundle tiny_1, but these files differ: fai"),
    (lambda path: write_campaign(path.with_name("other"), "HG002"), "HG002 is in more than one campaign"),
    (lambda path: write_campaign(path, "HG003", purpose="test", arms=["A3"]), "HG003 is kept back as the test genome"),
    (lambda path: write_campaign(path, "HG002", arms=["A3"]), "another arm, not only A3"),
    (lambda path: (write_campaign(path.with_name("other"), "HG001"), (path / "cpu-hours.json").write_text("{}")), "other has no cpu-hours.json, but another campaign has it"),
], ids=["not finished", "another depth", "another bundle", "genome twice", "test genome", "one arm", "hours of a part"])
def test_campaigns_that_do_not_fit_are_refused(start, tmp_path, change, reason):
    write_campaign(tmp_path / "one", "HG002", large=True)
    change(tmp_path / "one")
    assert reason in start().gwflow("status", check=False).stderr


def test_arms_that_ran_with_different_science_profiles_are_not_compared(start, tmp_path):
    """One campaign can have scores of two profiles, if somebody changed a threshold between the runs of its arms."""
    write_campaign(tmp_path / "one", "HG002", large=True)
    path = tmp_path / "one/out/HG002/A1/scores/resolve_pass/happy/scores.json"
    path.write_text(path.read_text().replace(MADE["ORIGIN"]["science_profile_sha256"], "1" * 64))
    run = start()
    run.run()
    with pytest.raises(AssertionError, match="HG002.A3.resolve_pass by hap.py with vcfeval and those of HG002.A1.resolve_pass by hap.py with vcfeval cannot be compared, because these differ: science_profile_sha256"):
        run.wait()


def test_the_laboratory_must_choose_the_margins(start, tmp_path):
    write_campaign(tmp_path / "one", "HG002", large=True)
    run = start()
    shutil.copy(EXAMPLE / "criteria.json", run.path)
    assert "The criteria have no margin, so nothing would decide" in run.gwflow("status", check=False).stderr
    criteria = json.loads((EXAMPLE / "criteria.json").read_text())
    criteria["scores"][0] |= {"scorer": "phase_errors"}
    criteria["scores"][1]["margins"][0]["recall"] = 0.01
    run.write("criteria.json", criteria)
    assert "The comparison cannot read phase_errors" in run.gwflow("status", check=False).stderr
