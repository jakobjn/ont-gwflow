"""What a laboratory director reads for each class of variants. test_published_values.py checks the numbers behind it."""

import hashlib
import json

import pytest
from acceptance_evidence import EXAMPLE, confirmed, criterion, documents, evaluate, judged, start

HG003, HG002 = ({"file": f"scores/{name}.json", "campaign": f"campaigns/{name[:5]}.json"} for name in ("HG003.happy", "HG002.truvari"))
SNPS = {"callset": "A3.resolve_pass", "scorer": "hap.py with vcfeval", "stratum": "all", "type": "SNP", "size": None}
DELETIONS = {"callset": "A3.resolve_pass", "scorer": "truvari", "stratum": "all", "type": "DEL", "size": "50-99"}
ORIGIN = json.loads((EXAMPLE / HG003["file"]).read_text())["origin"]
OTHER_MODEL = "dna_r10.4.1_e8.2_400bps_sup@v5.0.0"


@pytest.fixture
def judge(run_directory, runtime_image):
    return lambda *args, files={}, **options: evaluate(run_directory, runtime_image, documents(*args, **options) | files)


def test_every_class_of_the_example_is_judged_for_itself(run_directory, runtime_image):
    evaluation = evaluate(run_directory, runtime_image, {})
    classes = judged(evaluation)
    assert {key: entry["claimable"] for key, entry in classes.items()} == {
        "snv": True, "indel": False, "deletion": False, "repeat_expansion": False}
    release = json.loads((EXAMPLE / "release.json").read_text())["release"]
    assert evaluation["release"] == release and evaluation["criteria"] == {"name": "CRITERIA-1", "fixed_on": "2027-01-10"}

    snv = classes["snv"]["sensitivity"]
    assert (snv["right"], snv["total"], snv["samples"], snv["still_needed"], snv["reason"]) == (3_300_000, 3_320_000, 1, 0, None)
    assert 0.9938 < snv["lower_bound"] < 3_300_000 / 3_320_000
    # 450,000 of 500,000 are 90%. More variants of the same kind would not show 98%.
    indel = classes["indel"]["sensitivity"]
    assert indel["still_needed"] is None and "90.00% were found, which is below the target itself" in indel["reason"]
    # 40 of 40 is not 95%. That needs 59.
    assert classes["repeat_expansion"]["sensitivity"]["still_needed"] == 19
    assert "19 more are needed" in classes["repeat_expansion"]["sensitivity"]["reason"]
    assert classes["repeat_expansion"]["precision"] is None

    # A claim keeps what its scores were about, and the reads behind them. Without that, one for easy regions or a high depth would look like one for everything.
    autosomes, limitations = [f"chr{number}" for number in range(1, 23)], json.loads((EXAMPLE / "scores/HG003.happy.json").read_text())["limitations"]
    checksum = hashlib.sha256((EXAMPLE / "campaigns/HG003.json").read_bytes()).hexdigest()
    scope = {"genome": "HG003", "callset": "HG003.A3.resolve_pass", "scorer": "hap.py with vcfeval", "truth": "v4.2.1", "chromosomes": autosomes, "stratum": "all", "campaign_sha256": checksum,
             "limitations": limitations}
    assert limitations and classes["snv"]["scope"] == scope | {"type": "SNP", "shortest": None, "longest": None}
    assert classes["indel"]["scope"] == scope | {"type": "INDEL", "shortest": 1, "longest": 49}
    # Nothing counts for the deletions, and nobody states the regions of confirmed variants.
    assert classes["deletion"]["scope"] is classes["repeat_expansion"]["scope"] is None
    campaign = next(campaign for campaign in evaluation["campaigns"] if campaign["genome"] == "HG003")
    model = "dna_r10.4.1_e8.2_400bps_sup@v5.2.0"
    assert campaign == {"sha256": checksum, "genome": "HG003", "depth": 30, "seed": 1, "pipeline": "1.0.0", "runs": [
        {"run_id": "00000000-0000-4000-8000-000000000003", "basecall_model": model, "modified_base_model": f"{model}_5mCG_5hmCG@v2"}]}


def test_the_page_says_what_each_claim_covers(run_directory, runtime_image):
    run = start(run_directory, runtime_image, {})
    run.run()
    run.wait()
    text = (run.results / "acceptance/evaluation.html").read_text()
    assert "SNP, in the stratum all of the truth v4.2.1 of HG003, on chr1, chr2, " in text and "INDEL, from 1 to 49 bases, in the stratum all" in text
    assert "<td>HG003</td><td>30</td><td>1</td><td>00000000-0000-4000-8000-000000000003</td>" in text
    assert hashlib.sha256((EXAMPLE / "campaigns/HG003.json").read_bytes()).hexdigest() in text


def test_the_lengths_of_a_row_are_a_part_of_the_claim(run_directory, runtime_image):
    """Only HG002 has a truth for large variants, so nothing counts for them today. These scores are of a genome that somebody kept back."""
    kept_back = {name: json.loads((EXAMPLE / name).read_text().replace("HG002", "HG003").replace('"fit"', '"test"')) for name in ("scores/HG002.truvari.json", "campaigns/HG002.json")}
    kept_back[HG002["file"]]["origin"]["campaign_sha256"] = hashlib.sha256(json.dumps(kept_back[HG002["campaign"]], indent=2).encode()).hexdigest()
    sizes = {"short": "50-99", "all": "all"}
    classes = [criterion(key, 0.5, shown_by="scores", scores=DELETIONS | {"size": size}) for key, size in sizes.items()]
    found = judged(evaluate(run_directory, runtime_image, documents(classes, scores=[HG002]) | kept_back))
    assert {key: (found[key]["scope"]["shortest"], found[key]["scope"]["longest"]) for key in sizes} == {"short": (50, 99), "all": (50, None)}


def test_the_page_for_a_person_says_the_same(run_directory, runtime_image):
    """The numbers are rounded down, because a bound just below a target must not look like the target."""
    attack = """</td></table><script src="https://example.org/x.js">alert(1)</script>&lt;"""
    classes = [criterion("snv", 0.99, precision=0.95), criterion("cnv", 0.99) | {"title": attack}]
    run = start(run_directory, runtime_image, documents(classes, [confirmed("snv", 299, calls=(59, 0)), confirmed("cnv", 298, no_call=2, record="VAL-<b>")]))
    run.run()
    run.wait()
    text = (run.results / "acceptance/evaluation.html").read_text()
    assert "1 of 2 classes can be claimed" in text and "This page accepts nothing" in text
    assert "299 of 299 known variants found, in 12 people. This shows at least 99.00%." in text
    assert "298 of 298 known variants found, in 12 people. This shows at least 98.99%." in text, "It is 98.9998%"
    assert "The 298 known variants are too few to show the target. 1 more is needed" in text
    assert "2 without a result" in text and "judges the sensitivity and the precision only" in text
    for limitation in json.loads((run.results / "acceptance/evaluation.json").read_text())["limitations"]:
        assert limitation in text
    assert "<script" not in text and "&lt;script" in text and "&amp;lt;" in text and "VAL-&lt;b&gt;" in text
    assert "default-src 'none'" in text


def test_a_genome_that_the_rules_were_chosen_on_shows_nothing(judge):
    """HG002 is the only genome with a truth for large variants, and it found all 4,000 here. That is still no test."""
    by_scores = criterion("scored", 0.98, precision=0.98, shown_by="scores", scores=DELETIONS)
    by_patients = criterion("patients", 0.98, scores=DELETIONS)
    by_used = criterion("used", 0.5)
    classes = judged(judge([by_scores, by_patients, by_used], [confirmed("patients", 149), confirmed("used", 500, purpose="fit")], [HG002]))
    assert {key: entry["claimable"] for key, entry in classes.items()} == {"scored": False, "patients": True, "used": False}
    for name in ("sensitivity", "precision"):
        scored = classes["scored"][name]
        assert (scored["right"], scored["total"], scored["lower_bound"], scored["still_needed"]) == (0, 0, 0, 149)
        assert "HG002 was used to choose the rules" in scored["reason"], "The director reads why"
    assert "were used to choose the rules" in classes["used"]["sensitivity"]["reason"]
    # What does not count is shown as what it is.
    for key in ("scored", "patients"):
        shown, = classes[key]["not_counted"]
        assert shown["sensitivity"] == {"right": 4000, "total": 4000} and "HG002" in shown["source"] and "choose the rules" in shown["reason"]


def test_the_two_kinds_of_evidence_are_never_added(judge):
    """Three million variants of a genome would hide every variant that was missed in a patient."""
    patients = criterion("snv", 0.98, scores=SNPS)
    genome = criterion("genome", 0.98, shown_by="scores", scores=SNPS)
    classes = judged(judge([patients, genome], [confirmed("snv", 140, 9), confirmed("genome", 140, 9)], [HG003]))
    assert (classes["snv"]["claimable"], classes["genome"]["claimable"]) == (False, True)
    assert (classes["snv"]["sensitivity"]["right"], classes["snv"]["sensitivity"]["total"]) == (140, 149)
    for key, source in (("snv", "HG003"), ("genome", "VAL-genome")):
        shown, = classes[key]["not_counted"]
        assert source in shown["source"] and "criteria" in shown["reason"]


def test_both_targets_of_a_class_must_be_met(judge):
    classes = judged(judge(
        [criterion(key, 0.95, precision=0.95) for key in ("both", "false_calls", "unchecked")],
        [confirmed("both", 59, calls=(59, 0)), confirmed("false_calls", 59, calls=(58, 1)), confirmed("unchecked", 59)]))
    assert {key: entry["claimable"] for key, entry in classes.items()} == {"both": True, "false_calls": False, "unchecked": False}
    assert classes["false_calls"]["precision"]["still_needed"] == 93 - 59
    assert classes["unchecked"]["sensitivity"]["reason"] is None and "No evidence counts for the precision" in classes["unchecked"]["precision"]["reason"]
    assert classes["unchecked"]["precision"]["still_needed"] == 59


def test_a_variant_without_a_result_is_reported_apart(judge):
    """59 of 59 were found. If the 34 without a result counted as missed, nothing would be shown."""
    found = judged(judge([criterion("cnv", 0.95)], [confirmed("cnv", 59, no_call=34)]))["cnv"]
    assert found["claimable"] and found["sensitivity"]["no_call"] == 34
    # 59 of 93. The bound is that of the binomial distribution with 34 misses, from a normal approximation: about 0.55.
    assert 0.53 < found["sensitivity"]["lower_bound_with_no_calls"] < 0.57


@pytest.mark.parametrize("decision, claimable", [("do_not_count", False), ("count", True)])
def test_the_laboratory_decides_whether_reads_of_another_model_count(judge, decision, claimable):
    """The scores and their campaign state the model of the reads themselves."""
    accepted = "dna_r10.4.1_e8.2_400bps_sup@v5.2.0"
    of_another_model = {name: json.loads((EXAMPLE / name).read_text().replace(accepted, OTHER_MODEL)) for name in HG003.values()}
    of_another_model[HG003["file"]]["origin"]["campaign_sha256"] = hashlib.sha256(json.dumps(of_another_model[HG003["campaign"]], indent=2).encode()).hexdigest()
    classes = [criterion("snv", 0.99, shown_by="scores", scores=SNPS), criterion("cnv", 0.95)]
    evaluation = judge(classes, [confirmed("cnv", 59, basecall_model=OTHER_MODEL)], [HG003], criteria={"other_basecall_models": decision}, files=of_another_model)
    assert {entry["claimable"] for entry in evaluation["classes"]} == {claimable}
    # Whatever was decided, the reader sees the model.
    texts = [entry["reason"] for judged_class in evaluation["classes"] for entry in judged_class["not_counted"]] + evaluation["limitations"]
    assert sum(OTHER_MODEL in text for text in texts) == 2


@pytest.mark.parametrize("scores, wanted, change, message", [
    ([HG003, HG003 | {"file": "scores/again.json"}], SNPS, {}, "more than one genome or document counts"),
    ([HG003, HG002], SNPS, {}, "HG002.A3.resolve_pass from truvari, which no class of the criteria names"),
    ([HG003], SNPS | {"stratum": "allx"}, {}, "has 0 rows for the class snv"),
    ([HG003], SNPS, {"genome": "HG002", "callset": "HG002.A3.resolve_pass"}, "HG002 is a genome to choose rules on, but its scores say that it is a test"),
    ([HG003], SNPS, {"genome": "HG009", "callset": "HG009.A3.resolve_pass"}, "HG009 is not a benchmark genome"),
    ([HG003], SNPS, {"origin": ORIGIN | {"pipeline": "9.0.0"}}, "another version of the benchmark"),
    ([HG003], SNPS, {"origin": ORIGIN | {"campaign_sha256": "0" * 64}}, "campaign checksum"),
    ([HG003], SNPS, {"origin": ORIGIN | {"science_profile_sha256": "6" * 64}}, "these scores were made with another science profile than that of the release"),
    ([HG003], SNPS, {"origin": ORIGIN | {"depth": 60.0}}, "is not from the campaign campaigns/HG003.json, because these differ for HG003: depth"),
    ([HG003], SNPS, {"origin": ORIGIN | {"runs": [ORIGIN["runs"][0] | {"run_id": "another"}]}}, "because these differ for HG003: runs"),
    ([HG003 | {"campaign": "campaigns/HG002.json"}], SNPS, {}, "because these differ for HG003: purpose, runs"),
    ([HG003], SNPS, {"schema_version": 1}, "is not a document of scores that this program knows"),
])
def test_evidence_that_cannot_be_judged_stops_the_job(run_directory, runtime_image, scores, wanted, change, message):
    files = documents([criterion("snv", 0.99, shown_by="scores", scores=wanted)], scores=scores)
    files["scores/HG003.happy.json"] = files["scores/again.json"] = json.loads((EXAMPLE / "scores/HG003.happy.json").read_text()) | change
    run = start(run_directory, runtime_image, files)
    run.run()
    with pytest.raises(AssertionError, match=message):
        run.wait()


def test_changed_files_with_the_same_run_id_do_not_support_a_claim(run_directory, runtime_image):
    changed = (EXAMPLE / HG003["campaign"]).read_text().replace("/invented/HG003.bam", "/other/HG003.bam")
    run = start(run_directory, runtime_image, {HG003["campaign"]: changed})
    run.run()
    with pytest.raises(AssertionError, match="campaign checksum"):
        run.wait()


def test_a_published_alignment_cannot_substitute_for_a_laboratory_run(judge):
    files = {path: json.loads((EXAMPLE / path).read_text()) for path in HG003.values()}
    campaign = files[HG003["campaign"]]
    run, = campaign["genomes"][0]["runs"]
    delivery, = run.pop("files")
    del run["sample_id"], run["records"]
    run.update(path=delivery["path"], checksum=f"sha256:{delivery['sha256']}")
    files[HG003["file"]]["origin"]["campaign_sha256"] = hashlib.sha256(json.dumps(campaign, indent=2).encode()).hexdigest()
    evaluation = judge([criterion("snv", 0.99, shown_by="scores", scores=SNPS)], scores=[HG003],
                       criteria={"other_basecall_models": "count"}, files=files)
    entry, = evaluation["classes"]
    assert not entry["claimable"] and entry["scope"] is None
    assert "published alignment" in entry["not_counted"][0]["reason"]
