"""A review from the first run to the report, and what an operator reads if a review record cannot be used.

The review part of the pipeline runs with its real image on constructed results. Small Tasks take the place of the alignment and the callers.
"""

import gzip
import json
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
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr20\t100123\t.\tA\tG\t50\tPASS\t.\tGT\t0/1
"""
VARIANT = {"callset": "deepvariant/vcf", "chromosome": "chr20", "position": 100123, "reference": "A", "alternative": "G", "decision": "report",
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


def verdict(outcome):
    contamination = {"metric": "contamination", "value": 0.013, "threshold": {"flag_above": 0.01}, "provisional": True, "outcome": outcome,
                     "reason": None, "action": "Confirm the variants."}
    return {"schema_version": 1, "sample": "S1", "gate": "alignment", "outcome": outcome, "checks": [contamination], "information": [],
            "limitations": []}


@pytest.fixture
def start(run_directory, runtime_image, tmp_path):
    """Run the pipeline until the reviewers have something to read, for samples with the given outcomes of the gate.

    The arguments of all containers are in `run.containers`.
    """
    path, containers = recording(tmp_path)

    def start(*outcomes):
        samples = [sample(number) for number in range(1, len(outcomes) + 1)]
        content = {f"S{number}.json": verdict(outcome) for number, outcome in enumerate(outcomes, start=1)} | {
            f"{entry['key']}.vcf.gz": gzip.compress(CALLS.encode()) for entry in samples}
        run = run_directory(Path(__file__).with_name("reviewed_samples.py"), files=content | {
            "run.json": {"schema_version": 1, "samples": samples}, "site.toml": ""}, cores=3, env={
            "PATH": path, "WORKFLOW_SIF": runtime_image("gwflow-ont-clinical-report"), "BUNDLE": BUNDLE})
        run.containers = containers
        run.run()
        for number, outcome in enumerate(outcomes, start=1):
            if outcome == "stop":
                with pytest.raises(AssertionError):
                    run.wait(f"align__S{number}.A3")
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
    run = start("flag", "stop")
    stopped = {name for name in run.plan() if "__S2" in name and "verdict" not in name}
    assert planned(run) == (stopped, [])
    record = signed(run, "S1")
    run.write("reviews/S1.json", record)
    run.write("reviews/S2.json", record | {"sample": "S2", "sample_id": "LAB-2"})
    actions, messages = planned(run)
    assert actions == stopped | {"report__S1.A3"}
    assert "No report for S2: reviews/S2.json: a quality gate stopped the sample" in messages

    # The operator closes the stopped sample, as the README says.
    manifest = json.loads((run.path / "run.json").read_text())
    manifest["samples"][1]["closed"] = True
    run.write("run.json", manifest)
    assert planned(run) == ({"report__S1.A3"}, [])
    before = run.submissions()
    run.run()
    run.wait()
    after = run.submissions()
    assert {name for name in after if after[name] != before.get(name)} == {name for name in after if name.startswith("report__S1.A3")}
    report = (run.results / "S1/A3/report/report.html").read_text()
    for text in ("Report on sample LAB-1", "Not validated for clinical use", "chr20:100123 A &gt; G",
                 "Not assessed: variants of the mitochondrial genome", "Read the result cnv/cnvs.", ">Flag<", "tiny_1", sample(1)["runs"][0]["basecall_model"], "Ada Example"):
        assert text in report, text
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
    assert message.startswith("No report for S1: reviews/S1.json: these results changed after the review: cnv/cnvs, deepvariant/vcf, longcalld/")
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
                                              "candidate 1 is from the callset cnv/cnvs, but the callsets are deepvariant/vcf, "),
    "another release": (lambda record: record | {"release": record["release"] | {"science_profile": 0}},
                        f"it was signed for the science profile 0, and the current one is {VERSION}"),
    "a changed result": (lambda record: record | {"results": record["results"] | {"deepvariant/vcf": "c" * 64}},
                         "these results changed after the review: deepvariant/vcf"),
    "a new result": (lambda record: record | {"results": {name: value for name, value in record["results"].items() if name != "align/verdict"}},
                     "these results changed after the review: align/verdict"),
}


def test_a_record_that_does_not_fit_is_refused_and_stops_no_other_sample(start):
    run = start("pass", "flag")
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


RELEASE = Release("1.0.0", 7, "tiny_1")
MANIFEST = release_manifest(BUNDLE, packages=["gwflow-ont-one", "gwflow-ont-two"], pipeline="1.0.0", science_profile=7)
ACCEPTED = {"outcome": "accepted", "release": {"pipeline": "1.0.0", "science_profile": 7, "reference_bundle": "tiny_1"},
            "manifest_sha256": content_sha256(MANIFEST), "record": "ACC-7", "accepted_on": "2027-03-01"}


@pytest.fixture
def environment(tmp_path):
    """What Conda records about an environment that has exactly the packages of the release."""
    checksums = [package["sha256"] for package in MANIFEST["environment"]["packages"].values()]
    checksums += [package["conda_sha256"] for package in MANIFEST["packages"].values()]
    records = tmp_path / "environment/conda-meta"
    records.mkdir(parents=True)
    for number, checksum in enumerate(checksums):
        (records / f"{number}.json").write_text(json.dumps({"name": str(number), "sha256": checksum}))
    return records.parent


def test_an_accepted_release_loses_the_mark(environment):
    # The order and the layout of a manifest are not its content.
    manifest = {"acceptance": ACCEPTED} | dict(reversed(MANIFEST.items()))
    assert read_acceptance(manifest, RELEASE, local_images=False, environment=environment) == Acceptance("ACC-7", "2027-03-01")
    assert read_acceptance(manifest, RELEASE, local_images=True, environment=environment).startswith("The site profile names local images")


@pytest.mark.parametrize("change, reason", [
    ({"outcome": "refused"}, "The acceptance record does not say that the release was accepted."),
    ({"release": ACCEPTED["release"] | {"pipeline": "1.0.1"}}, "The acceptance record is for another release"),
    ({"release": ACCEPTED["release"] | {"reference_bundle": "tiny_2"}}, "The acceptance record is for another release"),
    ({"manifest_sha256": "0" * 64}, "The release manifest changed after the acceptance."),
    ({"manifest_sha256": None}, "The release manifest changed after the acceptance."),
    ({"record": ""}, "The acceptance record lacks its name or its date."),
    ({"accepted_on": None}, "The acceptance record lacks its name or its date."),
])
def test_an_acceptance_record_that_does_not_count_leaves_the_mark(environment, change, reason):
    manifest = MANIFEST | {"acceptance": ACCEPTED | change}
    assert read_acceptance(manifest, RELEASE, local_images=False, environment=environment).startswith(reason)


@pytest.mark.parametrize("part", [name for name in MANIFEST if name != "schema_version"])
def test_a_manifest_that_changes_after_the_acceptance_loses_it(environment, part):
    changed = MANIFEST[part] | {"changed": {}}
    found = read_acceptance(MANIFEST | {"acceptance": ACCEPTED, part: changed}, RELEASE, local_images=False, environment=environment)
    assert found == "The release manifest changed after the acceptance."


def test_a_release_without_an_acceptance_record_has_the_mark(environment):
    for manifest, reason in ((None, "This release has no acceptance record."),
                             (MANIFEST, "The release manifest has no acceptance record."),
                             (MANIFEST | {"acceptance": None}, "The release manifest has no acceptance record.")):
        assert read_acceptance(manifest, RELEASE, local_images=False, environment=environment) == reason


@pytest.mark.parametrize("change", ["another package", "one more package", "one package less", "no checksum", "no Conda environment"])
def test_an_environment_that_is_not_the_one_of_the_release_leaves_the_mark(environment, change):
    record = environment / "conda-meta/2.json"
    if change == "another package":
        record.write_text(json.dumps({"name": "2", "sha256": "0" * 64}))
    elif change == "one more package":
        record.with_name("3.json").write_text(json.dumps({"name": "3", "sha256": "0" * 64}))
    elif change == "one package less":
        record.unlink()
    elif change == "no checksum":
        record.write_text(json.dumps({"name": "2"}))
    else:
        environment = environment / "nothing"
    found = read_acceptance(MANIFEST | {"acceptance": ACCEPTED}, RELEASE, local_images=False, environment=environment)
    assert found == "The installed packages are not exactly those in the release manifest."
