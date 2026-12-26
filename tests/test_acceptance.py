"""From the evidence for a release to a report without its mark. Several packages take part, so the test is here."""

import json

import pytest
from acceptance_evidence import EXAMPLE, RELEASE, confirmed, criterion, documents, start
from gwflow_ont_clinical_report import Release
from gwflow_ont_production.release import read_acceptance
from gwflow_ont_reference_bundle import schema_problems as release_problems
from gwflow_ont_release_manifest import ACCEPTANCE_SCHEMA, RELEASE_SCHEMA, content_sha256
from gwflow_ont_samples import schema_problems
from gwflow_ont_scores import SCORES_SCHEMA, SV_SCORES_SCHEMA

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


def test_an_accepted_release_takes_the_mark_off(evaluated, monkeypatch):
    # The installation cannot be that of an invented release. tests/test_release.py tests its check in real Conda environments.
    monkeypatch.setattr("gwflow_ont_production.release.installation_problem", lambda manifest: None)
    release = Release(**RELEASE["release"])
    run = evaluated(snv=59, cnv=58)
    assert read_acceptance(released(run), release, local_images=False) == "The release manifest has no acceptance record."

    run.command(*ATTACH, *SIGNED)
    manifest = released(run)
    assert schema_problems(manifest["acceptance"], ACCEPTANCE_SCHEMA) == []
    assert content_sha256(manifest) == content_sha256(RELEASE), "The acceptance is not a part of the content"
    found = read_acceptance(manifest, release, local_images=False)
    assert (found.record, found.accepted_on) == ("ACC-7", "2027-03-01")
    assert {entry["key"]: entry["claimable"] for entry in found.classes} == {"snv": True, "cnv": False}
    # The evaluation belongs to this release only.
    changed = manifest | {"source": {"commit": "b" * 40}}
    assert read_acceptance(changed, release, local_images=False) == "The release manifest changed after the acceptance."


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
    for name, schema in ("HG003.happy", SCORES_SCHEMA), ("HG002.truvari", SV_SCORES_SCHEMA):
        assert schema_problems(json.loads((EXAMPLE / f"scores/{name}.json").read_text()), schema) == []
