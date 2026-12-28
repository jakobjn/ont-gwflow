"""From the evidence for a release to a report without its mark. Several packages take part, so the test is here."""

import csv
import json
from dataclasses import asdict
from itertools import takewhile

import pytest
from acceptance_evidence import EXAMPLE, RELEASE, confirmed, criterion, documents, start
from gwflow_ont_benchmark.campaign import CAMPAIGN_SCHEMA
from gwflow_ont_clinical_report import Release
from gwflow_ont_production.release import read_acceptance
from gwflow_ont_reference_bundle import schema_problems as release_problems
from gwflow_ont_release_manifest import ACCEPTANCE_SCHEMA, RELEASE_SCHEMA, content_sha256
from gwflow_ont_samples import schema_problems
from gwflow_ont_scores import SCORES_SCHEMA, SV_SCORES_SCHEMA
from review_documents import Page
from workspace import ROOT

REPORT = "gwflow-ont-clinical-report"
MARK = "Not validated for clinical use"

ATTACH = "gwflow-ont-acceptance", "attach", "release.json", "--evaluation", "results/acceptance/evaluation.json"
SIGNED = "--record", "ACC-7", "--accepted-on", "2027-03-01"


@pytest.fixture
def evaluated(run_directory, runtime_image):
    """A run directory with a finished evaluation. `found` has the known variants that were found of each class, out of the same number."""
    def evaluated(**found):
        run = start(run_directory, runtime_image, documents([criterion(key, 0.95) for key in found], [confirmed(key, number) for key, number in found.items()]))
        run.run()
        run.wait()
        return run
    return evaluated


def released(run):
    return json.loads((run.path / "release.json").read_text())


@pytest.fixture
def written_report(run_directory, runtime_image):
    """Sign the review in the example of the report package, and return the report for an acceptance."""
    def written_report(acceptance):
        example = ROOT / "packages/tools" / REPORT / "example"
        read_profile = 'profile = tomllib.loads((here / "profile.toml").read_text())'
        workflow = (example / "workflow.py").read_text()
        assert read_profile in workflow
        workflow = workflow.replace(read_profile, f'{read_profile}\nimport json\nprofile["acceptance"] = json.loads((here / "acceptance.json").read_text())')
        run = run_directory(example, files={"workflow.py": workflow, "acceptance.json": asdict(acceptance)}, env={"WORKFLOW_SIF": runtime_image(REPORT)})
        run.run()
        run.wait()
        record = json.loads((run.results / "S1/review/unsigned.json").read_text())
        # The example has a pathogenic ClinVar entry. A report that leaves it out needs a reason.
        assert record["page"]["must_decide"] == ["small_1"]
        with (run.results / "S1/review/candidates.tsv").open(newline="") as table:
            row = next(row for row in csv.DictReader(table, delimiter="\t", quoting=csv.QUOTE_NONE) if row["id"] == "small_1")
        record["variants"] = [json.loads(row["entry_for_the_record"]) | {
            "decision": "leave_out", "comment": "It does not explain the symptoms.", "about_question": None, "name_parents": None}]
        signatures = [{"name": f"Person {number}", "staff_id": f"P{number}", "signed_on": "2027-03-02", "comment": ""} for number in (1, 2)]
        run.write("signed.json", record | {"sample_id": "LAB-1", "conclusion": ["Nothing explains the symptoms."], "signatures": signatures})
        run.run()
        run.wait()
        return Page((run.results / "S1/report/report.html").read_text())
    return written_report


@pytest.mark.parametrize("found, unclaimed", [({"snv": 59}, None), ({"snv": 59, "cnv": 58}, "Class cnv")])
def test_an_accepted_release_takes_the_mark_off_the_report(evaluated, written_report, monkeypatch, found, unclaimed):
    """59 of 59 shows 95%, and 58 of 58 does not. So the mark then stays for that class, and names it."""
    # The installation cannot be that of an invented release. tests/test_release.py tests its check in real Conda environments.
    monkeypatch.setattr("gwflow_ont_production.release.installation_problem", lambda manifest: None)
    release = Release(**RELEASE["release"])
    run = evaluated(**found)
    assert read_acceptance(released(run), release, local_images=False) == "The release manifest has no acceptance record."

    run.command(*ATTACH, *SIGNED)
    manifest = released(run)
    assert schema_problems(manifest["acceptance"], ACCEPTANCE_SCHEMA) == []
    assert content_sha256(manifest) == content_sha256(RELEASE), "The acceptance is not a part of the content"
    # The evaluation belongs to this release only.
    changed = manifest | {"source": {"commit": "b" * 40}}
    assert read_acceptance(changed, release, local_images=False) == "The release manifest changed after the acceptance."

    report = written_report(read_acceptance(manifest, release, local_images=False))
    assert report.row("Acceptance record") == "ACC-7, 2027-03-01"
    # What was looked for in this sample stands beside what the laboratory validated.
    kinds = report.rows.index(["Kind", "Looked for in this sample", "Validated by the laboratory"])
    looked = {row[0]: row[2] for row in takewhile(lambda row: len(row) == 3, report.rows[kinds:])}
    assert looked["Class snv"] == "Yes. Found: At least 95.04% (target 95%), 59 of 59 in 12 people"
    assert looked["Inversions"] == "No. The acceptance record does not have this kind."
    if unclaimed:
        assert report.text.count(MARK) == report.text.count(f"{MARK}: {unclaimed}") > 4
        too_few = "The 58 known variants are too few to show the target. 1 more is needed, if all of them are found."
        assert looked[unclaimed] == f"No. {too_few}" and f"{too_few} At least 94.96%" in report.everything
    else:
        assert MARK not in report.text


def test_the_report_says_on_what_a_claim_was_measured(run_directory, runtime_image, written_report, monkeypatch):
    """HG003 has a truth for small changes on chr1 to chr22 only. The reader of the report must see that, and the depth of the reads."""
    monkeypatch.setattr("gwflow_ont_production.release.installation_problem", lambda manifest: None)
    run = start(run_directory, runtime_image, {})
    run.run()
    run.wait()
    run.command(*ATTACH, *SIGNED)
    manifest = released(run)
    assert schema_problems(manifest["acceptance"], ACCEPTANCE_SCHEMA) == []
    evaluation = json.loads((run.results / "acceptance/evaluation.json").read_text())
    assert manifest["acceptance"]["campaigns"] == evaluation["campaigns"] and {campaign["genome"] for campaign in evaluation["campaigns"]} == {"HG002", "HG003"}

    report = written_report(read_acceptance(manifest, Release(**RELEASE["release"]), local_images=False))
    title = next(entry["title"] for entry in evaluation["classes"] if entry["key"] == "snv")
    kinds = report.rows.index(["Kind", "Looked for in this sample", "Validated by the laboratory"])
    looked = {row[0]: row[2] for row in takewhile(lambda row: len(row) == 3, report.rows[kinds:])}
    assert looked[title].startswith("Yes (chr1 to chr22 only). Found: At least ")
    measured, = (row[3] for row in report.rows if len(row) == 4 and row[0] == title)
    assert measured == "Only on chr1 to chr22, in the regions where the truth of HG003 is certain"
    assert ["HG003", "30", "00000000-0000-4000-8000-000000000003", "dna_r10.4.1_e8.2_400bps_sup@v5.2.0", "dna_r10.4.1_e8.2_400bps_sup@v5.2.0_5mCG_5hmCG@v2"] in report.rows


def test_what_cannot_be_accepted_leaves_the_manifest_as_it_was(evaluated):
    run = evaluated(snv=59)
    before = (run.path / "release.json").read_text()

    def refused(message, *args):
        result = run.command(*(args or (*ATTACH, *SIGNED)), check=False)
        assert result.returncode and message in result.stderr, result.stderr
        assert (run.path / "release.json").read_text() == before

    refused("--accepted-on", *ATTACH, "--record", "ACC-7", "--accepted-on", "1 March")
    refused("--record", *ATTACH, "--record", " ", "--accepted-on", "2027-03-01")
    refused("before the first result", *ATTACH, "--record", "ACC-7", "--accepted-on", "2027-01-31")
    refused("is not the manifest of a release", "gwflow-ont-acceptance", "attach", "criteria.json", *ATTACH[3:], *SIGNED)
    refused("is not an evaluation", *ATTACH[:4], "criteria.json", *SIGNED)

    evaluation = (run.results / "acceptance/evaluation.json").read_text()
    # What gwflow retains is read-only, so the changed copies are other files.
    none = run.write("none.json", evaluation.replace('"claimable": true', '"claimable": false'))
    refused("No class of variants can be claimed", *ATTACH[:4], none, *SIGNED)
    other = run.write("other.json", evaluation.replace(content_sha256(RELEASE), "0" * 64))
    refused("The evaluation is for another release", *ATTACH[:4], other, *SIGNED)

    run.command(*ATTACH, *SIGNED)
    before = (run.path / "release.json").read_text()
    refused("has an acceptance record already, ACC-7")


def test_the_checksum_of_a_release_is_printed_for_the_evidence(run_directory):
    run = run_directory(EXAMPLE)
    assert run.command("gwflow-ont-acceptance", "checksum", "release.json").stdout == f"{content_sha256(RELEASE)}\n"


def test_the_example_has_documents_as_the_real_programs_write_them():
    """The scorers and `./dev release` follow these schemas, so the evaluation can read what they write."""
    assert release_problems(RELEASE, RELEASE_SCHEMA) == []
    for name, schema in ("scores/HG003.happy", SCORES_SCHEMA), ("scores/HG002.truvari", SV_SCORES_SCHEMA), ("campaigns/HG003", CAMPAIGN_SCHEMA), ("campaigns/HG002", CAMPAIGN_SCHEMA):
        assert schema_problems(json.loads((EXAMPLE / f"{name}.json").read_text()), schema) == []
