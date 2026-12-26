"""A review from the first run to the report, and what an operator reads if a review record cannot be used.

The review part of the pipeline runs with its real image on constructed results. Small Tasks take the place of the alignment and the callers.
"""

import gzip
import json
import re
import tomllib
from importlib.resources import files
from pathlib import Path

import pytest
from containers import recording
from gwflow_ont_clinical_report import Acceptance, Release
from gwflow_ont_production.release import read_acceptance
from gwflow_ont_release_manifest import content_sha256
from release_manifests import release_manifest

BUNDLE = Path(__file__).resolve().parents[5] / "fixtures/reference/bundles/tiny_1/bundle.json"
VERSION = tomllib.loads(files("gwflow_ont_science_profile").joinpath("science-profile.toml").read_text())["version"]
CALLS = """##fileformat=VCFv4.2
##CONFIRM=<ID=not_validated,Description="Nothing is validated yet.">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr20\t100123\t.\tA\tG\t50\tcheck\tCALLERS=longcalld;MERGE=one_caller;ERROR_MODES=phased_consensus;ZYGOSITY=heterozygous;WHY_CHECK=one_error_mode;CONFIRM=not_validated\tGT\t0/1
"""
VARIANT = {"callset": "integration/vcf", "chromosome": "chr20", "position": 100123, "reference": "A", "alternative": "G", "decision": "report",
           "comment": ""}


def sample(number):
    models = json.loads(BUNDLE.read_text())["basecall_models"][0]
    return {
        "key": f"S{number}", "sample_id": f"LAB-{number}",
        "referral": {"specimen_type": "blood", "hpo_terms": [], "gene_panel": None,
                     "consent": dict.fromkeys(["secondary_findings", "reanalysis", "data_reuse"], False)},
        "runs": [{"key": "R1", "run_id": f"run-{number}", "sequencer_software": "MinKNOW 25.09.16", "basecall_model": models["basecall"],
                  "modified_base_model": models["modified"], "files": [{"path": f"reads_{number}.bam", "format": "uBAM", "sha256": "0" * 64}],
                  "records": {"count": 1, "bases": 1, "digest": str(number) * 64}}]}


def verdict(outcome, gate="alignment"):
    contamination = {"metric": "contamination", "value": 0.013, "threshold": {"flag_above": 0.01}, "provisional": True, "outcome": outcome,
                     "reason": None, "action": "Confirm the variants."}
    return {"schema_version": 1, "sample": "S1", "gate": gate, "outcome": outcome, "checks": [contamination], "information": [],
            "limitations": []}


@pytest.fixture
def start(run_directory, runtime_image, tmp_path):
    """Run the pipeline until the reviewers have something to read, for samples with the given outcomes of both gates.

    The arguments of all containers are in `run.containers`.
    """
    path, containers = recording(tmp_path)

    def start(*outcomes):
        samples = [sample(number) for number in range(1, len(outcomes) + 1)]
        content = {f"S{number}.json": verdict(outcome) for number, (outcome, _) in enumerate(outcomes, start=1)} | {
            f"S{number}.calls.json": verdict(outcome, "variant calling") for number, (_, outcome) in enumerate(outcomes, start=1)} | {
            f"{entry['key']}.vcf.gz": gzip.compress(CALLS.encode()) for entry in samples}
        run = run_directory(Path(__file__).with_name("reviewed_samples.py"), files=content | {
            "run.json": {"schema_version": 1, "samples": samples}, "site.toml": ""}, cores=3, env={
            "PATH": path, "WORKFLOW_SIF": runtime_image("gwflow-ont-clinical-report"), "BUNDLE": BUNDLE})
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


def signed(run, key, **fields):
    """The unsigned record of a sample with what two people add."""
    record = json.loads((run.results / f"{key}/A3/review/unsigned.json").read_text())
    people = [{"name": name, "staff_id": staff_id, "signed_on": "2026-12-20", "comment": ""}
              for name, staff_id in (("Ada Example", "AE1"), ("Bo Sample", "BS2"))]
    return record | {"sample_id": f"LAB-{key[1:]}", "signatures": people, "candidates": [VARIANT]} | fields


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
    for key in ("S2", "S3"):
        assert f"No report for {key}: reviews/{key}.json: a quality gate stopped the sample" in messages

    # The operator closes the stopped samples, as the README says.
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
    report = (run.results / "S1/A3/report/report.html").read_text()
    for text in ("Report on sample LAB-1", "Not validated for clinical use", "chr20:100123 A &gt; G",
                 "<td>heterozygous (GT 0/1)</td><td>check: one error mode</td><td>longcalld</td><td>phased consensus</td><td>not validated</td>",
                 "one error mode: There is only one independent kind of evidence.", "not validated: Nothing is validated yet.",
                 "Read the result cnv/cnvs.", ">Flag<",
                 "Not assessed: Small variants and large deletions of the mitochondrial genome. The reference bundle has no mitoscope_fasta.",
                 "Long stretches in which both copies of a chromosome are the same: this report cannot show them.", "Read the result modules/homozygosity_result.",
                 "Inversions, translocations, and complex rearrangements: this report cannot show them.", "Read the result modules/severus_result.",
                 "Not assessed: The length of repeats that can cause a disease. The laboratory has not chosen which repeats to look at.",
                 "Not assessed: The methylation of imprinted regions in each haplotype. The science profile of this pipeline switches this module off. The license of modkit allows",
                 "Not assessed: SMN1 and SMN2 (spinal muscular atrophy), PMS2 (Lynch syndrome), GBA1 (Gaucher disease). ",
                 "Checks after the alignment", "Checks after the variant calling", "tiny_1", sample(1)["runs"][0]["basecall_model"], "Ada Example"):
        assert text in report, text
    assert "Read the result modules/mitoscope_result." not in report, "A module that did not run looks like one that did"
    for gene in ("SMN1", "SMN2", "NAIP", "PMS2", "RSPH10B", "GBA1", "MTX1"):
        assert re.search(rf"nor its absence can be trusted: [^<]*\b{gene}\b", report), gene
    readable = [path for name in (".gwf", "work", "results") for path in (run.path / name).rglob("*")
                if path.is_file() and not path.is_symlink() and path.stat().st_mode & 0o004]
    assert any(path.is_relative_to(run.path / ".gwf/logs") for path in readable)
    assert "What was not assessed" in run.containers.read_text(), "The arguments do not show the program of the report"
    for private in (b"Ada Example", b"AE1", b"LAB-1"):
        assert not [path for path in [*readable, run.containers] if private in path.read_bytes()], private

    # A record that is no longer valid leaves the earlier report behind, so the operator is told.
    run.write("reviews/S1.json", record | {"signatures": []})
    assert planned(run)[1][1].endswith("S1/A3/report/report.html was made from an earlier review. Do not use it.")
    run.write("reviews/S1.json", record)
    assert planned(run) == (set(), [])

    # A caller finds other variants, so what the reviewers saw is no longer the result.
    run.write("S1.vcf.gz", gzip.compress(CALLS.replace("0/1", "1/1").encode()))
    run.run()
    run.wait("review__S1.A3")
    actions, (message,) = planned(run)
    assert actions == set()
    assert message.startswith("No report for S1: reviews/S1.json: these results changed after the review: cnv/cnvs, integration/vcf, modules/")
    assert not (run.results / "S1/A3/report/report.html").exists()


SAME_PERSON = [{"name": "Ada Example", "staff_id": "AE1", "signed_on": "2026-12-20", "comment": ""},
               {"name": "ada example", "staff_id": "ZZ9", "signed_on": "2026-12-20", "comment": ""}]


REFUSED = {
    "no JSON": (lambda record: "{", "it is not valid JSON"),
    "no record": (lambda record: [], "The document must be of type object"),
    "no signature": (lambda record: record | {"signatures": []}, "signatures must have at least 2 entries. Two different people have to sign."),
    "one signer twice": (lambda record: record | {"signatures": SAME_PERSON}, "signatures 1 and 2 have the same name, but two different people have to sign"),
    "another sample": (lambda record: record | {"sample": "S1"}, "it is the review of another sample"),
    "another sample ID": (lambda record: record | {"sample_id": "LAB-1"}, "its sample ID is not the one in the run manifest"),
    "a new run": (lambda record: record | {"runs": {}}, "these sequencing runs were added, removed, or changed after the review: R1"),
    "a removed run": (lambda record: record | {"runs": record["runs"] | {"R2": "a" * 64}},
                      "these sequencing runs were added, removed, or changed after the review: R2"),
    "a callset that the report cannot show": (lambda record: record | {"candidates": [VARIANT | {"callset": "cnv/cnvs"}]},
                                              "candidate 1 is from the callset cnv/cnvs, but the callsets are integration/vcf"),
    "another release": (lambda record: record | {"release": record["release"] | {"science_profile": 0}},
                        f"it was signed for the science profile 0, and the current one is {VERSION}"),
    "the callset of a single caller": (lambda record: record | {"candidates": [VARIANT | {"callset": "longcalld/sv_vcf"}]},
                                      "candidate 1 is from the callset longcalld/sv_vcf, but the callsets are integration/vcf"),
    "a changed result": (lambda record: record | {"results": record["results"] | {"integration/vcf": "c" * 64}},
                         "these results changed after the review: integration/vcf"),
    "a new result": (lambda record: record | {"results": {name: value for name, value in record["results"].items() if name != "align/verdict"}},
                     "these results changed after the review: align/verdict"),
    "a removed flag": (lambda record: record | {"quality": record["quality"][:1]}, "its part `quality` is not what the pipeline wrote"),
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
    run.write("release.json", release_manifest(BUNDLE))
    run.write("site.toml", '[release]\nmanifest = "release.json"\n')
    assert planned(run) == ({"report__S1.A3"}, ["Reports say that they are not validated for clinical use. The release manifest has no acceptance record."])


def test_a_family_that_is_listed_after_the_report_needs_a_new_review(start):
    run = start(("pass", "pass"), ("pass", "pass"))
    for key in ("S1", "S2"):
        run.write(f"reviews/{key}.json", signed(run, key))
    assert planned(run) == ({"report__S1.A3", "report__S2.A3"}, [])
    run.run()
    run.wait()
    reports = {key: run.results / f"{key}/A3/report/report.html" for key in ("S1", "S2")}
    alone = reports["S1"].read_text()
    assert "family/" not in alone and "can be new" not in alone

    manifest = json.loads((run.path / "run.json").read_text())
    run.write("run.json", manifest | {"families": [{"key": "F1", "proband": "S1", "mother": "S2"}]})
    # Not even the plan offers a report from the earlier review, before anything of the family is computed.
    actions, messages = planned(run)
    assert "report__S1.A3" not in actions and "review__S1.A3" in actions and "report__S2.A3" not in actions
    assert messages == ["No report for S1: reviews/S1.json: these results changed after the review: family/family, family/new_variants, family/versions",
                        f"{reports['S1']} was made from an earlier review. Do not use it."]
    run.run()
    run.wait()
    run.write("reviews/S1.json", signed(run, "S1"))
    assert planned(run) == ({"report__S1.A3"}, [])
    run.run()
    run.wait()
    report = reports["S1"].read_text()
    assert "Which parent each variant is from, and which variants can be new: this report cannot show them. " in report and "Read the result family/family." in report
    # The values that nobody validated are named only if they made a result.
    for value in ("<td>family/check</td><td>fits up to</td><td>0.05</td>", "<td>family/compare</td><td>max distance</td><td>500</td>"):
        assert value in report and value not in alone


RELEASE = Release("1.0.0", 7, "tiny_1")
MANIFEST = release_manifest(BUNDLE, pipeline="1.0.0", science_profile=7)
SNVS = {"key": "snv", "title": "Single-nucleotide variants", "claimable": True, "precision": None, "sensitivity": {
    "target": 0.95, "shown_by": "confirmed", "source": "VAL-1", "samples": 12, "right": 59, "total": 59, "no_call": 0, "lower_bound": 0.950492,
    "lower_bound_with_no_calls": 0.950492, "shown": True, "still_needed": 0, "reason": None}}
ACCEPTED = {"schema_version": 1, "outcome": "accepted", "release": {"pipeline": "1.0.0", "science_profile": 7, "reference_bundle": "tiny_1"},
            "manifest_sha256": content_sha256(MANIFEST), "record": "ACC-7", "accepted_on": "2027-03-01", "criteria": "CRITERIA-1",
            "evaluation_sha256": "e" * 64, "classes": [SNVS]}


@pytest.fixture
def installed(monkeypatch):
    """Let the installation be that of the release. tests/test_release.py tests its check in real Conda environments."""
    monkeypatch.setattr("gwflow_ont_production.release.installation_problem", lambda manifest: None)


def test_an_accepted_release_loses_the_mark(installed):
    # The order and the layout of a manifest are not its content.
    manifest = {"acceptance": ACCEPTED} | dict(reversed(MANIFEST.items()))
    assert read_acceptance(manifest, RELEASE, local_images=False) == Acceptance("ACC-7", "2027-03-01", [SNVS])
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
