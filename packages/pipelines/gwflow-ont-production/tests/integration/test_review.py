"""A review from the first run to the report, and what an operator reads if a review record cannot be used.

The review part of the pipeline runs with its real image on an invented sample. Small Tasks take the place of everything before it. The tests of gwflow-ont-clinical-report check what both documents say.
"""

import csv
import json
import shutil
import tomllib
from importlib.resources import files
from pathlib import Path

import pytest
import review_files
from containers import recording
from gwflow_ont_clinical_report import Acceptance, Release
from gwflow_ont_production.release import read_acceptance
from gwflow_ont_production.review import TITLES
from gwflow_ont_release_manifest import content_sha256
from in_image import in_image
from release_manifests import release_manifest
from review_documents import Page, Sample

BUNDLE = Path(__file__).resolve().parents[5] / "fixtures/reference/bundles/tiny_1/bundle.json"
GUIDE = Path(__file__).resolve().parents[2] / "docs/operating.md"
VERSION = tomllib.loads(files("gwflow_ont_science_profile").joinpath("science-profile.toml").read_text())["version"]
# Two people can report each of these, although most of them have no genotype.
REPORTED = {"small_1": "KCNQ2 c.821C>T (p.Thr274Met), chr20:100,123", "sv_INV_1": "HTT: Inversion of 900,000 bases, chr4:400,000-1,300,000", "sv_BND_1": "BCR, ABL1: Junction of two places, chr22:120,500 and chr9:280,100",
            "sv_DUP_1": "CDKL5: Duplication of 12,000 bases, chrX:150,000-162,000", "depth_DEL_chr1_600000_1200000": "Deletion of 600,000 bases, chr1:600,000-1,200,000"}


def sample(number):
    models = json.loads(BUNDLE.read_text())["basecall_models"][0]
    return {
        "key": f"S{number}", "sample_id": f"LAB-{number}", "referral": review_files.REFERRAL,
        "runs": [{"key": "R1", "run_id": f"run-{number}", "sequencer_software": "MinKNOW 25.09.16", "basecall_model": models["basecall"],
                  "modified_base_model": models["modified"], "files": [{"path": f"reads_{number}.bam", "format": "uBAM", "sha256": "0" * 64}],
                  "records": {"count": 1, "bases": 1, "digest": str(number) * 64}}]}


def verdicts(outcomes):
    """The verdicts of the first two gates, with the given outcomes."""
    judged = review_files.verdicts(contamination={"pass": 0.0004, "flag": 0.013, "stop": 0.05}[outcomes[0]])
    called = judged["calls/verdict"]
    if outcomes[1] != "pass":
        called |= {"outcome": outcomes[1], "checks": [check | {"outcome": outcomes[1]} if check["metric"] == "ti_tv_ratio" else check for check in called["checks"]]}
    assert (judged["align/verdict"]["outcome"], called["outcome"]) == outcomes
    return judged


@pytest.fixture(scope="module")
def invented(runtime_image, tmp_path_factory):
    """The files of one invented sample. All samples of these tests have the same ones, besides their verdicts."""
    return Sample(tmp_path_factory.mktemp("sample") / "files", runtime_image("gwflow-ont-clinical-report"), review_files.normal(with_parents=False, others=0), more=review_files.family_results() | {
        "family/versions": {"pysam": "0.23.3"}})


@pytest.fixture
def start(run_directory, runtime_image, invented, tmp_path):
    """Run the pipeline until the reviewers have something to read, for samples with the given outcomes of the first two gates.

    The arguments of all containers are in `run.containers`.
    """
    path, containers = recording(tmp_path)

    def start(*outcomes):
        samples = [sample(number) for number in range(1, len(outcomes) + 1)]
        bundle = json.loads(BUNDLE.read_text())
        bundle["files"] = {name: {"path": getattr(invented.genome, field).name, "size": getattr(invented.genome, field).stat().st_size, "sha256": "0" * 64, "source": bundle["files"]["fasta"]["source"]}
                           for name, field in (("fasta", "fasta"), ("fai", "fai"), ("genes_gff3", "genes"))}
        run = run_directory(Path(__file__).with_name("reviewed_samples.py"), files={
            "run.json": {"schema_version": 1, "samples": samples}, "site.toml": "", "bundle.json": bundle, **{path.name: path for path in vars(invented.genome).values()}},
            cores=3, env={"PATH": path, "WORKFLOW_SIF": runtime_image("gwflow-ont-clinical-report")})
        for entry, judged in zip(samples, outcomes, strict=True):
            directory = run.path / "given" / entry["key"]
            shutil.copytree(invented.given, directory)
            for name, verdict in verdicts(judged).items():
                (directory / name.replace("/", "_")).write_text(json.dumps(verdict))
            run.write(f"{entry['key']}.json", {name: str(directory / path.name) for name, path in invented.results.items()})
        run.containers = containers
        run.run()
        for number, judged in enumerate(outcomes, start=1):
            if "stop" in judged:
                with pytest.raises(AssertionError):
                    run.wait(f"{'align' if judged[0] == 'stop' else 'calls'}__S{number}.A3")
            else:
                run.wait(f"review__S{number}.A3")
        return run
    return start


def entries(run, key, names=REPORTED, **fields):
    """The entries of some candidates, as the reviewers copy them from the table of the bundle."""
    with (run.results / f"{key}/A3/review/candidates.tsv").open(newline="") as rows:
        found = {row["id"]: json.loads(row["entry_for_the_record"]) for row in csv.DictReader(rows, delimiter="\t", quoting=csv.QUOTE_NONE)}
    return [found[name] | {"decision": "report", "comment": "It fits the symptoms.", "about_question": True} | fields for name in names]


def left_out(run, key, name="mito_1"):
    """A candidate that ClinVar has as pathogenic, and that nobody reports. It needs a decision, or there is no report."""
    return entries(run, key, [name], decision="leave_out", comment="It is not about the question.", about_question=None)


def signed(run, key, **fields):
    """The unsigned record of a sample with what two people add."""
    record = json.loads((run.results / f"{key}/A3/review/unsigned.json").read_text())
    people = [{"name": name, "staff_id": staff_id, "signed_on": "2026-12-20", "comment": ""}
              for name, staff_id in (("Ada Example", "AE1"), ("Bo Sample", "BS2"))]
    return record | {"sample_id": f"LAB-{key[1:]}", "signatures": people, "conclusion": ["The variant in KCNQ2 explains the seizures."], "variants": [*entries(run, key), *left_out(run, key)]} | fields


def planned(run):
    """The Tasks that the next run would start, and what the operator reads beside the progress messages of gwflow."""
    result = run.gwflow("status", "--json")
    actions = {row["name"]: row["next_action"] for row in json.loads(result.stdout)["tasks"]}
    return {name for name, action in actions.items() if action != "reuse"}, [line for line in result.stderr.splitlines() if not line.endswith("...")]


def test_the_second_run_makes_only_the_report_of_a_reviewed_sample(start):
    run = start(("flag", "flag"), ("stop", "pass"), ("pass", "stop"))
    stopped = {"align__S2.A3", "align__S2.A3/gate", *(f"calls__S2.A3{child}" for child in ("", "/verdict", "/callers", "/gate")), "review__S2.A3",
               "calls__S3.A3", "calls__S3.A3/gate", "review__S3.A3"}
    assert planned(run) == (stopped, [])
    record = signed(run, "S1")
    run.write("reviews/S1.json", record)
    for number in (2, 3):
        run.write(f"reviews/S{number}.json", record | {"sample": f"S{number}", "sample_id": f"LAB-{number}"})
    actions, messages = planned(run)
    assert actions == stopped | {"report__S1.A3"}
    jobs = run.status("report__S1.A3", details=True)["report__S1.A3"]["jobs"]
    assert f"| The report | 1 | {len(jobs)} |" in GUIDE.read_text().splitlines()
    for key in ("S2", "S3"):
        assert f"No report for {key}: reviews/{key}.json: a quality gate stopped the sample" in messages

    # The operator closes the stopped samples, as the guide says.
    manifest = json.loads((run.path / "run.json").read_text())
    for entry in manifest["samples"][1:]:
        entry["closed"] = True
    run.write("run.json", manifest)
    assert planned(run) == ({"report__S1.A3"}, [])
    before = run.submissions()
    run.run()
    run.wait()
    after = run.submissions()
    assert {name for name in after if after[name] != before.get(name)} == {name for name in after if name.startswith("report__S1.A3")}
    assert_the_documents_fit_the_sample(run)
    assert_nobody_else_can_read_about_the_sample(run)

    # A record that is no longer valid leaves the earlier report behind, so the operator is told.
    run.write("reviews/S1.json", record | {"signatures": []})
    assert planned(run)[1][1].endswith("S1/A3/report/report.html was made from an earlier review. Do not use it.")
    run.write("reviews/S1.json", record)
    assert planned(run) == (set(), [])

    # A caller finds other variants, so what the reviewers saw is no longer the result.
    genes = run.path / "given/S1/integration_genes"
    genes.write_text(genes.read_text().replace("0.71", "0.72"))
    run.run()
    run.wait("review__S1.A3")
    actions, messages = planned(run)
    assert actions == set()
    assert messages == ["No report for S1: reviews/S1.json: these results changed after the review: integration/genes"]
    assert not (run.results / "S1/A3/report/report.html").exists()


def assert_the_documents_fit_the_sample(run):
    review, report = (Page((run.results / "S1/A3" / name).read_text()) for name in ("review/review.html", "report/report.html"))
    for title in REPORTED.values():
        name, _, place = title.partition(", chr")
        assert report.text_of("li", title), title
        assert name in review.everything and place.partition(" and ")[0] in review.everything, title
    for page in review, report:
        for text in "Not validated for clinical use", "tiny_1", "HP:0001263", "contamination", "The genes there are SMN1, SMN2,":
            assert text in page.everything, text
    for text in ("Report on sample LAB-1", "Ada Example", sample(1)["runs"][0]["basecall_model"], "The variant in KCNQ2 explains the seizures.", str(VERSION)):
        assert text in report.everything + report.title, text
    # What the reviewers must not find on their page
    assert "LAB-1" not in review.everything
    for title in TITLES["repeats"], TITLES["severus"]:
        assert title in review.everything, title
    # The settings that nobody validated
    assert {("longcalld", "min base quality", "10"), ("integration", "max distance", "500"), ("review", "best", "30")} <= {tuple(row) for row in report.rows}


def assert_nobody_else_can_read_about_the_sample(run):
    readable = [path for name in (".gwf", "work", "results", "referrals") for path in (run.path / name).rglob("*") if path.is_file() and not path.is_symlink() and path.stat().st_mode & 0o004]
    assert any(path.is_relative_to(run.path / ".gwf/logs") for path in readable)
    # What people wrote is in no file that others can read. The stand-ins for the earlier Tasks do not protect theirs.
    for private in (b"Ada Example", b"AE1", b"LAB-1", b"explains the seizures", b"It fits the symptoms."):
        assert not [path for path in [*readable, run.containers] if private in path.read_bytes()], private
    own = [path for path in readable if not {"align__", "calls__"} & {part[:7] for part in path.parts} and "calls" not in path.parts]
    for private in (b"HP:0001250", b"KCNQ2", b"epilepsy"):
        assert not [path for path in [*own, run.containers] if private in path.read_bytes()], private
    assert "What was not looked at" in run.containers.read_text(), "The arguments do not show the program of the report"


SAME_PERSON = [{"name": "Ada Example", "staff_id": "AE1", "signed_on": "2026-12-20", "comment": ""},
               {"name": "ada example", "staff_id": "ZZ9", "signed_on": "2026-12-20", "comment": ""}]


REFUSED = {
    "no JSON": (lambda record: "{", "it is not valid JSON"),
    "no record": (lambda record: [], "The document must be of type object"),
    "an old record": (lambda record: record | {"schema_version": 1}, "it was written for version 1 of the review record, and this release needs version 3. Copy review/unsigned.json again"),
    "no signature": (lambda record: record | {"signatures": []}, "signatures must have at least 2 entries. Two different people have to sign."),
    "one signer twice": (lambda record: record | {"signatures": SAME_PERSON}, "signatures 1 and 2 have the same name, but two different people have to sign"),
    "an open decision": (lambda record: record | {"variants": record["variants"][:-1]}, "1 entry that needs a decision has none, or no reason. The review page lists them."),
    "another sample": (lambda record: record | {"sample": "S1"}, "it is the review of another sample"),
    "another sample ID": (lambda record: record | {"sample_id": "LAB-1"}, "its sample ID is not the one in the run manifest"),
    "a new run": (lambda record: record | {"runs": {}}, "these sequencing runs were added, removed, or changed after the review: R1"),
    "a removed run": (lambda record: record | {"runs": record["runs"] | {"R2": "a" * 64}},
                      "these sequencing runs were added, removed, or changed after the review: R2"),
    "another release": (lambda record: record | {"release": record["release"] | {"science_profile": 0}},
                        f"it was signed for the science profile 0, and the current one is {VERSION}"),
    "something beside the question": (lambda record: record | {"variants": [entry | {"about_question": False} for entry in record["variants"][:1]]},
                                      "variant 1 is reported, but it is not about the question of the referral, and the patient has not agreed to such findings"),
    "a consent that the patient did not give": (lambda record: record | {"page": record["page"] | {"secondary_findings": True}}, "the consent of the patient to other findings changed after the review"),
    "a changed result": (lambda record: record | {"results": record["results"] | {"annotation/variants": "c" * 64}},
                         "these results changed after the review: annotation/variants"),
    "a new result": (lambda record: record | {"results": {name: value for name, value in record["results"].items() if name != "align/verdict"}},
                     "these results changed after the review: align/verdict"),
    "a removed flag": (lambda record: record | {"quality": record["quality"][:1]}, "its part `quality` is not what the pipeline wrote"),
    "another page": (lambda record: record | {"page": record["page"] | {"candidates": 1}}, "its part `page` is not what the pipeline wrote"),
}


def test_a_record_that_does_not_fit_is_refused_and_stops_no_other_sample(start):
    run = start(("pass", "pass"), ("flag", "pass"))
    run.write("reviews/S1.json", signed(run, "S1"))
    good = signed(run, "S2")
    for case, (change, reason) in REFUSED.items():
        run.write("reviews/S2.json", change(good))
        actions, messages = planned(run)
        assert actions == {"report__S1.A3"}, case
        assert any(line.startswith(f"No report for S2: reviews/S2.json: {reason}") for line in messages), (case, messages)
        assert all("S2" in line and "Ada" not in line and "S1" not in line for line in messages), (case, messages)
    run.write("reviews/S2.json", good | {"sample_id": "LAB-1", "results": {}, "runs": {}})
    assert len(planned(run)[1]) == 3, "All reasons are reported at once"
    (run.path / "reviews/S2.json").unlink()
    (run.path / "reviews/S2.json").mkdir()
    assert planned(run) == ({"report__S1.A3"}, ["No report for S2: reviews/S2.json: it cannot be read: Is a directory"])
    assert run.gwflow("run", "--dry-run").returncode == 0

    (run.path / "reviews/S2.json").rmdir()
    run.write("reviews/s2.json", good)
    assert planned(run) == ({"report__S1.A3"}, ["reviews/s2.json fits no sample of the run manifest"])
    # A manifest of the release that has no acceptance record yet does not take the mark off.
    (run.path / "reviews/s2.json").unlink()
    run.write("release.json", release_manifest(run.path / "bundle.json"))
    run.write("site.toml", '[release]\nmanifest = "release.json"\n')
    actions, messages = planned(run)
    assert messages == ["Reports say that they are not validated for clinical use. The release manifest has no acceptance record."]
    # Both documents give the reason, so both have to be written again. The signatures still count, because the results are the same.
    assert actions == {"review__S1.A3", "review__S2.A3", "report__S1.A3"}


def test_a_consent_that_the_patient_takes_back_counts_at_once(start):
    run = start(("pass", "pass"))
    manifest = json.loads((run.path / "run.json").read_text())
    agreed = json.loads(json.dumps(manifest))
    agreed["samples"][0]["referral"]["consent"]["secondary_findings"] = True
    run.write("run.json", agreed)
    run.run()
    run.wait()
    beside = signed(run, "S1", variants=[*entries(run, "S1", ["mito_1"], about_question=False), *left_out(run, "S1", "small_1")])
    run.write("reviews/S1.json", beside)
    assert planned(run) == ({"report__S1.A3"}, [])
    run.write("run.json", manifest)
    actions, messages = planned(run)
    assert actions == {"review__S1.A3"}, "Only the review reads the consent"
    assert messages == ["No report for S1: reviews/S1.json: the consent of the patient to other findings changed after the review"]


def test_a_family_that_is_listed_after_the_report_needs_a_new_review(start, invented, tmp_path):
    run = start(("pass", "pass"), ("pass", "pass"))
    for key in ("S1", "S2"):
        run.write(f"reviews/{key}.json", signed(run, key))
    assert planned(run) == ({"report__S1.A3", "report__S2.A3"}, [])
    run.run()
    run.wait()
    reports = {key: run.results / f"{key}/A3/report/report.html" for key in ("S1", "S2")}
    alone = Page(reports["S1"].read_text())
    assert "mother" not in alone.everything

    manifest = json.loads((run.path / "run.json").read_text())
    run.write("run.json", manifest | {"families": [{"key": "F1", "proband": "S1", "mother": "S2"}]})
    # Not even the plan offers a report from the earlier review, before anything of the family is computed.
    actions, messages = planned(run)
    assert "report__S1.A3" not in actions and "review__S1.A3" in actions and "report__S2.A3" not in actions
    assert messages == ["No report for S1: reviews/S1.json: these results changed after the review: family/family, family/joint_calls, family/new_variants, family/versions",
                        f"{reports['S1']} was made from an earlier review. Do not use it."]
    run.run()
    run.wait()
    review = run.results / "S1/A3/review"
    shutil.copy(review / "mother.bam", tmp_path)
    assert int(in_image(invented.image, tmp_path, "samtools view --count mother.bam")) > 0 and not (review / "father.bam").exists()
    assert "Comparison with the parents" in Page((review / "review.html").read_text()).sections
    # The reviewers have to say whether the report may name a parent.
    run.write("reviews/S1.json", signed(run, "S1"))
    assert planned(run)[1][0].startswith("No report for S1: reviews/S1.json: name_parents must be true or false for variant 1")
    run.write("reviews/S1.json", signed(run, "S1", variants=[*entries(run, "S1", name_parents=False), *left_out(run, "S1")]))
    assert planned(run) == ({"report__S1.A3"}, [])
    run.run()
    run.wait()
    report = Page(reports["S1"].read_text())
    assert "Where an entry says nothing about the parents, ask the laboratory." in report.everything
    # The values that nobody validated are named only if they made a result.
    for row in ["family/check", "fits up to", "0.05"], ["family/compare", "max distance", "500"]:
        assert row in report.rows and row not in alone.rows


RELEASE = Release("1.0.0", 7, "tiny_1")
MANIFEST = release_manifest(BUNDLE, pipeline="1.0.0", science_profile=7)
CAMPAIGN = {"sha256": "c" * 64, "genome": "HG003", "depth": 30, "seed": 1, "pipeline": "1.0.0",
            "runs": [{"run_id": "run-7", "basecall_model": "sup@v5.2.0", "modified_base_model": "5mC@v2"}]}
SCOPE = {"genome": "HG003", "callset": "HG003.A3.resolve_pass", "scorer": "hap.py with vcfeval", "truth": "v4.2.1", "chromosomes": ["chr1", "chr2"], "stratum": "all", "type": "SNP",
         "shortest": None, "longest": None, "campaign_sha256": CAMPAIGN["sha256"], "limitations": ["It is only an example."]}
SNVS = {"key": "snv", "title": "Single-nucleotide variants", "claimable": True, "precision": None, "scope": SCOPE, "sensitivity": {
    "target": 0.95, "shown_by": "confirmed", "source": "VAL-1", "samples": 12, "right": 59, "total": 59, "no_call": 0, "lower_bound": 0.950492,
    "lower_bound_with_no_calls": 0.950492, "shown": True, "still_needed": 0, "reason": None}}
ACCEPTED = {"schema_version": 2, "outcome": "accepted", "release": {"pipeline": "1.0.0", "science_profile": 7, "reference_bundle": "tiny_1"},
            "manifest_sha256": content_sha256(MANIFEST), "record": "ACC-7", "accepted_on": "2027-03-01", "criteria": "CRITERIA-1",
            "campaigns": [CAMPAIGN], "evaluation_sha256": "e" * 64, "classes": [SNVS]}


@pytest.fixture
def installed(monkeypatch):
    """Let the installation be that of the release. tests/test_release.py tests its check in real Conda environments."""
    monkeypatch.setattr("gwflow_ont_production.release.installation_problem", lambda manifest: None)


def test_an_accepted_release_loses_the_mark(installed):
    # The order and the layout of a manifest are not its content.
    manifest = {"acceptance": ACCEPTED} | dict(reversed(MANIFEST.items()))
    assert read_acceptance(manifest, RELEASE, local_images=False) == Acceptance("ACC-7", "2027-03-01", [SNVS], [CAMPAIGN])
    assert read_acceptance(manifest, RELEASE, local_images=True).startswith("The site profile names local images")


@pytest.mark.parametrize("change, reason", [
    ({"outcome": "refused"}, "The acceptance record does not say that the release was accepted."),
    ({"release": ACCEPTED["release"] | {"pipeline": "1.0.1"}}, "The acceptance record is for another release"),
    ({"release": ACCEPTED["release"] | {"reference_bundle": "tiny_2"}}, "The acceptance record is for another release"),
    ({"manifest_sha256": "0" * 64}, "The release manifest changed after the acceptance."),
    ({"manifest_sha256": None}, "The release manifest changed after the acceptance."),
    ({"record": ""}, "The acceptance record cannot be used: record must not be empty."),
    ({"accepted_on": None}, "The acceptance record cannot be used: accepted_on must be of type string"),
    # Without the classes, nobody could tell what was validated.
    ({"classes": []}, "The acceptance record cannot be used: classes must not be empty."),
    # An earlier record does not say on which regions, chromosomes, and lengths a class was measured, so the report could not say it either.
    ({"schema_version": 1}, "The acceptance record cannot be used: schema_version must be 2"),
    ({"classes": [{name: value for name, value in SNVS.items() if name != "scope"}]}, "The acceptance record cannot be used: classes[0]"),
    ({"campaigns": [CAMPAIGN | {"genome": "HG002"}]}, "The acceptance record cannot be used: The scope of a class names a campaign that the acceptance does not have."),
    ({"classes": [SNVS | {"scope": None, "sensitivity": SNVS["sensitivity"] | {"shown_by": "scores"}}]}, "The acceptance record cannot be used: A claim based on scores needs their scope."),
    ({"campaigns": []}, "The acceptance record cannot be used: The scope of a class names a campaign that the acceptance does not have."),
    ({"classes": [SNVS | {"claimable": False}]}, "The acceptance record claims no class of variants."),
])
def test_an_acceptance_record_that_does_not_count_leaves_the_mark(installed, change, reason):
    manifest = MANIFEST | {"acceptance": ACCEPTED | change}
    assert read_acceptance(manifest, RELEASE, local_images=False).startswith(reason)


@pytest.mark.parametrize("part", [name for name in MANIFEST if name != "schema_version"])
def test_a_manifest_that_changes_after_the_acceptance_loses_it(installed, part):
    changed = MANIFEST[part] | {"changed": {}}
    found = read_acceptance(MANIFEST | {"acceptance": ACCEPTED, part: changed}, RELEASE, local_images=False)
    assert found == "The release manifest changed after the acceptance."


def test_a_release_without_an_acceptance_record_has_the_mark(installed):
    for manifest, reason in ((None, "This release has no acceptance record."),
                             (MANIFEST, "The release manifest has no acceptance record."),
                             (MANIFEST | {"acceptance": None}, "The release manifest has no acceptance record.")):
        assert read_acceptance(manifest, RELEASE, local_images=False) == reason


def test_a_development_checkout_has_the_mark_even_with_an_acceptance_record():
    """These tests run in one, so nothing is replaced here."""
    found = read_acceptance(MANIFEST | {"acceptance": ACCEPTED}, RELEASE, local_images=False)
    assert found == "The package gwf is not imported from the environment of the release."
