"""Compare invented arms, and expect the numbers that follow from them by hand. test_intervals.py checks the intervals."""

import json
import math
import runpy
from pathlib import Path

import pytest

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
MADE = runpy.run_path(EXAMPLE / "make_scores.py")


@pytest.fixture
def start(run_directory, runtime_image):
    image = runtime_image("gwflow-ont-arm-comparison")
    return lambda files=None: run_directory(EXAMPLE, files=files, env={"WORKFLOW_SIF": image})


@pytest.fixture
def compare(start):
    def compare(files=None):
        """The comparison of the example, with other files, and the page for a person."""
        run = start(files)
        run.run()
        run.wait()
        return json.loads((run.results / "comparison/comparison.json").read_text()), (run.results / "comparison/comparison.html").read_text()
    return compare


def contrast(comparison, first, second="A3"):
    found, = (item for item in comparison["contrasts"] if (item["first"], item["second"]) == (first, second))
    return found


def lines(found):
    return {(line["scorer"], line["stratum"], line["type"], line["size"], line["metric"]): line for line in found["lines"]}


def test_the_rule_is_applied_to_the_arms_of_the_example(compare):
    comparison, _ = compare()
    assert [(item["first"], item["second"], item["verdict"]) for item in comparison["contrasts"]] == [("A1", "A3", "met"), ("A2", "A3", "worse"), ("A1", "A2", None)]
    better, worse = contrast(comparison, "A1"), contrast(comparison, "A2")
    # Both genomes have 1600 SNPs, of which 400 are in repeats. In each, A1 finds 10 more than A3, and A2 finds 40 fewer. All of these are in repeats.
    # HG002 has 140 deletions. A2 finds 36 fewer.
    assert {key: (line["first"]["right"], line["first"]["total"], line["second"]["right"], line["difference"], line["outcome"]) for key, line in lines(better).items()
            if key[-1] == "recall"} == {
        ("happy", "all", "SNP", "all", "recall"): (3176, 3200, 3156, 0.00625, "better"),
        ("happy", "repeats", "SNP", "all", "recall"): (780, 800, 760, 0.025, "better"),
        ("truvari", "all", "DEL", "all", "recall"): (136, 140, 136, 0, "non_inferior"),
        ("truvari", "all", "DEL", "50-99", "recall"): (76, 80, 76, 0, "not_judged"),
        ("truvari", "all", "DEL", "100+", "recall"): (60, 60, 60, 0, "not_judged")}
    assert {key[:-1]: (line["difference"], line["outcome"]) for key, line in lines(worse).items() if key[-1] == "recall"} == {
        ("happy", "all", "SNP", "all"): (-0.025, "worse"), ("happy", "repeats", "SNP", "all"): (-0.1, "worse"),
        ("truvari", "all", "DEL", "all"): (round(-36 / 140, 8), "worse"), ("truvari", "all", "DEL", "50-99"): (-0.45, "not_judged"),
        ("truvari", "all", "DEL", "100+"): (0, "not_judged")}
    assert better["deciding"] == 6
    assert lines(better)["happy", "all", "SNP", "all", "recall"]["by_genome"] == {"HG001": 0.00625, "HG002": 0.00625}
    assert lines(better)["truvari", "all", "DEL", "all", "recall"]["by_genome"] == {"HG002": 0}


def test_the_cost_of_each_arm_is_beside_its_differences(compare, start):
    comparison, page = compare()
    # The sum of both genomes in cpu-hours.json.
    assert contrast(comparison, "A1")["cpu_hours"] == {
        "A1": {"alignment": {"jobs": 12, "reserved": 1820, "used": 1400, "lost_jobs": 2, "lost": 80}, "calling": {"jobs": 160, "reserved": 1020, "used": 600, "lost_jobs": 0, "lost": 0}},
        "A3": {"alignment": {"jobs": 6, "reserved": 420, "used": 300, "lost_jobs": 0, "lost": 0}, "calling": {"jobs": 160, "reserved": 1020, "used": 600, "lost_jobs": 0, "lost": 0}}}
    # 2840 hours are 1420 for each of the two genomes, and 1440 are 720.
    assert "A1 reserved 1,420 CPU hours for each genome, and A3 reserved 720" in page and "These hours are invented." in page
    assert "80 more were lost for A1, and 0 for A3" in page


def test_hours_that_are_missing_are_not_taken_for_none(start):
    hours = json.loads((EXAMPLE / "cpu-hours.json").read_text())
    run = start({"cpu-hours.json": hours | {"rows": hours["rows"][1:]}})
    run.run()
    with pytest.raises(AssertionError, match="The CPU hours have no alignment of HG001 in A1"):
        run.wait()
    workflow = (EXAMPLE / "workflow.py").read_text().replace('CpuHours.load([here / "cpu-hours.json"])', "None")
    run = start({"workflow.py": workflow})
    run.run()
    run.wait()
    assert "The CPU hours were not measured" in (run.results / "comparison/comparison.html").read_text()


def test_a_person_reads_the_same_on_the_page(compare):
    attack = """</td><script>alert(1)</script>&lt;"""
    workflow = (EXAMPLE / "workflow.py").read_text().replace('"All numbers are invented."', repr(attack))
    comparison, page = compare({"workflow.py": workflow})
    assert "changes nothing in production" in page and "Invented margins of the example, fixed on 2027-01-10" in page
    assert "A1 meets the adoption rule. It is non-inferior to A3 in all 6 comparisons that decide, and better in 2 of them." in page
    assert "A2 does not meet the adoption rule. It is worse than A3 by more than the margin in 3 of 6 comparisons." in page
    # The interval is rounded away from the difference, so a limit never looks better than it is.
    line = lines(contrast(comparison, "A1"))["happy", "all", "SNP", "all", "recall"]
    assert "+0.6250" in page and f"{math.floor(line['low'] * 1e6) / 1e4:+.4f} to {math.ceil(line['high'] * 1e6) / 1e4:+.4f}" in page
    assert "99.2500% (3,176 of 3,200)" in page
    assert "resolve_pass/truvari: all DEL 50-99, recall" in page.partition("These comparisons do not decide")[2]
    assert "A1 compared with A2" in page and "Without a rule" in page
    assert attack in comparison["limitations"]
    for limitation in set(comparison["limitations"]) - {attack}:
        assert limitation in page
    assert "<script" not in page and "&lt;script" in page and "&amp;lt;" in page and "default-src 'none'" in page


def test_the_same_seed_gives_the_same_files(start):
    def files(run):
        run.run()
        run.wait()
        return [(run.results / f"comparison/comparison.{kind}").read_bytes() for kind in ("json", "html")]
    first = files(start())
    assert first == files(start())
    criteria = (EXAMPLE / "criteria.json").read_text()
    other = [json.loads(document) for document, _ in (first, files(start({"criteria.json": criteria.replace('"seed": 27', '"seed": 28')})))]
    limits = [[(line["low"], line["high"]) for line in lines(contrast(comparison, "A1")).values()] for comparison in other]
    assert all(one != another for one, another in zip(*limits)), "Another seed draws other windows"


NAME = "scores/HG002/A1/resolve_pass/happy"


def changed_scores(**fields):
    return {f"{NAME}/scores.json": json.loads((EXAMPLE / NAME / "scores.json").read_text()) | fields}


def changed_criteria(change):
    document = json.loads((EXAMPLE / "criteria.json").read_text())
    change(document["scores"])
    return {"criteria.json": document}


@pytest.mark.parametrize("files, reason", [
    # A decision of hap.py that this program does not count would otherwise shift the result without a trace.
    ({f"{NAME}/places.gz": MADE["packed"](MADE["vcf"](MADE["small"]([200, 201], false=(5, 250))))},
     "The variants of HG002.A1.resolve_pass by happy are not those that its scores count in all/SNP/all: truth_tp 1588 and 1598, truth_fn 12 and 2"),
    (changed_scores(purpose="test"), "with the purpose test"),
    (changed_scores(callset="HG002.A3.resolve_pass"), "are for HG002.A3.resolve_pass"),
    # The version of the pipeline alone would not show that somebody changed a threshold.
    (changed_scores(origin=MADE["ORIGIN"] | {"science_profile_sha256": "1" * 64}),
     "The scores of HG002.A1.resolve_pass by hap.py with vcfeval and those of HG001.A1.resolve_pass by hap.py with vcfeval cannot be compared, because these differ: science_profile_sha256."),
    (changed_scores(origin=MADE["ORIGIN"] | {"pipeline": "another", "depth": 60.0}), "because these differ: pipeline, depth."),
    (changed_scores(origin=MADE["ORIGIN"] | {"campaign_sha256": "3" * 64}), "because these differ: campaign_sha256."),
    (changed_scores(origin=MADE["ORIGIN"] | {"seed": 2}), "HG002.A1.resolve_pass by hap.py with vcfeval cannot be compared, because these differ: seed."),
    (changed_scores(truth="a newer truth"), "by happy have the truth invented, but those of HG002.A1.resolve_pass have a newer truth"),
    (changed_criteria(lambda scores: scores[0]["margins"].pop()), "The criteria have no entry for the rows repeats/SNP/all of resolve_pass/happy"),
    (changed_criteria(lambda scores: scores[0]["margins"][0]["strata"].append("MHC")), "The scores of resolve_pass/happy have no rows MHC/SNP/all, which the criteria name"),
], ids=["other variants", "test genome", "another arm", "another profile", "another pipeline", "other campaign", "other reads", "another truth", "row without a margin", "margin without a row"])
def test_scores_that_do_not_fit_stop_the_comparison(start, files, reason):
    run = start(files)
    run.run()
    with pytest.raises(AssertionError) as failure:
        run.wait()
    assert reason in str(failure.value)
    assert not (run.results / "comparison").exists()
