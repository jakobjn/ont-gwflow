"""What an operator can do with a reference release, up to the plan. `run_local.py` executes the example."""

import functools
import hashlib
import json
import re
import shutil
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Thread

import pytest

PACKAGE = Path(__file__).resolve().parents[2]
EXAMPLE = PACKAGE / "example"
FIXTURE = PACKAGE.parents[2] / "fixtures/reference"
BUNDLE = "bundles/tiny_1/bundle.json"
PANEL = "a" * (1 << 20) + "b"
CONSUMER = """
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_minimap2 import IndexParameters, ReferenceFasta, minimap2_index
from gwflow_ont_reference_fetch import load_bundle

bundle = load_bundle("bundles/tiny_1/bundle.json", checksums=False)
gwf = Workflow()
gwf.task(minimap2_index(reference=ReferenceFasta(bundle.path("fasta")), parameters=IndexParameters(),
                        image=Path("placeholder.sif").resolve()), alias="consumer")
"""


@pytest.fixture
def example(run_directory):
    """The example with placeholder images, and changes to its definition."""
    def create(**changes):
        run = run_directory(EXAMPLE)
        image = run.placeholder_image()
        with (run.path / "site.toml").open("a") as site:
            site.write(f'[images]\nfetch = "{image}"\nminimap2 = "{image}"\n')
        run.definition = json.loads((EXAMPLE / "reference.json").read_text()) | changes
        run.write("reference.json", run.definition)
        return run
    return create


@pytest.fixture
def bundle(run_directory, tmp_path):
    """A run directory that holds a copy of the finished fixture bundle, and one Task that reads it."""
    entry = tmp_path / "workflow.py"
    entry.write_text(CONSUMER)
    run = run_directory(entry)
    shutil.copytree(FIXTURE, run.path, dirs_exist_ok=True)
    run.placeholder_image()
    return run


def file_in(run, name):
    document = json.loads((run.path / BUNDLE).read_text())
    return (run.path / BUNDLE).parent / document["files"][name]["path"]


def verify(run):
    result = run.command("ont-reference", "verify", BUNDLE, check=False)
    return result.returncode, result.stdout + result.stderr


def planned(run):
    """The Tasks to run, without the digests in their keys."""
    return {re.sub(r"\.[0-9a-f]{8}$", "", name) for name, action in run.plan().items() if action == "run"}


def test_the_plan_fetches_indexes_and_writes_the_manifest(example):
    assert planned(example()) == {"fetch__fasta", "minimap2__fasta", "bundle__tiny_1"}


def test_a_release_with_one_more_file_adds_only_its_fetch_and_a_manifest(example):
    run = example()
    first = run.plan()
    genes = run.definition["sources"]["fasta"] | {"file": "genes.gff3", "decompress": False,
                                                  "checksum": "md5:" + "0123456789abcdef" * 2}
    run.write("downloads/genes.gff3", "")
    run.write("reference.json", run.definition | {"release": "tiny_2",
                                                  "sources": run.definition["sources"] | {"genes": genes}})
    assert run.plan().keys() - first.keys() == {"fetch__genes.01234567", "bundle__tiny_2"}


def test_a_release_with_another_index_setting_leaves_the_old_index_in_place(example):
    run = example()
    first = run.plan()
    run.write("reference.json", run.definition | {"release": "tiny_2", "minimap2": {"preset": "map-ont"}})
    second = run.plan()
    assert first.keys() - second.keys() == {"bundle__tiny_1", *(name for name in first if name.startswith("minimap2__"))}
    assert planned(run) == {"fetch__fasta", "minimap2__fasta", "bundle__tiny_2"}


def test_every_problem_of_a_definition_is_reported_at_once(example):
    fasta = {"file": "../tiny.fa", "decompress": True, "checksum": "c981", "version": "1", "license": "CC0"}
    run = example(release="a/b", sources={"fasta": fasta}, basecall_models=[], minimap2={"preset": "sr"}, extra=1)
    result = run.gwflow("status", check=False)
    assert result.returncode
    for problem in ("release", "sources.fasta.checksum", "sources.fasta.file", "basecall_models", "preset", "extra"):
        assert problem in result.stderr


@pytest.mark.parametrize("field", ["version", "license", "checksum"])
def test_a_source_needs_its_version_license_and_checksum(example, field):
    run = example()
    fasta = run.definition["sources"]["fasta"]
    for changed in (fasta | {field: ""}, {name: value for name, value in fasta.items() if name != field}):
        run.write("reference.json", run.definition | {"sources": {"fasta": changed}})
        status = run.gwflow("status", check=False)
        assert status.returncode and "sources.fasta" in status.stderr and field in status.stderr


def test_a_source_needs_a_url_or_an_explanation(example):
    run = example()
    del run.definition["sources"]["fasta"]["note"]
    run.write("reference.json", run.definition)
    assert "url, or a note" in run.gwflow("status", check=False).stderr


def test_resources_cannot_choose_a_partition(example):
    run = example()
    site = run.path / "site.toml"
    site.write_text(site.read_text().replace("cores = 2", 'cores = 2\nqueue = "fast"'))
    assert "queue" in run.gwflow("status", check=False).stderr


def test_a_complete_bundle_is_accepted(bundle):
    assert verify(bundle) == (0, "tiny_1: 4 files match the manifest\n")
    assert bundle.plan() == {"consumer": "run"}


@pytest.mark.parametrize("name", ["fasta", "minimap2_index", "fai", "dict"])
def test_a_replaced_file_of_the_same_size_is_refused(bundle, name):
    path = file_in(bundle, name)
    content = path.read_bytes()
    path.write_bytes(content[:-2] + bytes([content[-2] ^ 1]) + content[-1:])
    status, output = verify(bundle)
    assert status == 1 and f"{name}: " in output and hashlib.sha256(path.read_bytes()).hexdigest() in output


def test_a_file_without_a_clear_right_to_clinical_use_is_listed(bundle):
    document = json.loads((bundle.path / BUNDLE).read_text())
    document["files"]["fasta"]["source"] |= {"clinical_use": "forbidden", "note": "The license is for research"}
    bundle.write(BUNDLE, document)
    assert verify(bundle) == (0, "tiny_1: 4 files match the manifest\n"
                                 "fasta: clinical use is forbidden. The license is for research\n")


def test_a_doubt_about_clinical_use_needs_an_explanation(example):
    run = example()
    fasta = run.definition["sources"]["fasta"] | {"clinical_use": "unclear", "url": "https://example.org/tiny.fa.gz"}
    del fasta["note"]
    for clinical_use, problem in (("unclear", "sources.fasta: clinical_use needs a note that says why"),
                                  ("yes", "sources.fasta.clinical_use")):
        run.write("reference.json", run.definition | {"sources": {"fasta": fasta | {"clinical_use": clinical_use}}})
        assert problem in run.gwflow("status", check=False).stderr


def test_a_workflow_does_not_load_with_a_truncated_or_missing_file(bundle):
    index, fai = file_in(bundle, "minimap2_index"), file_in(bundle, "fai")
    index.write_bytes(index.read_bytes()[:-1])
    fai.unlink()
    status = bundle.gwflow("status", check=False)
    for failed, output in (verify(bundle), (status.returncode, status.stderr)):
        assert failed and "minimap2_index: " in output and "fai: " in output and "is missing" in output


def test_an_edited_manifest_is_refused(bundle):
    document = json.loads((bundle.path / BUNDLE).read_text())
    document["basecall_models"][0].pop("caller_models")
    document["files"]["fasta"]["sha256"] = "0"
    bundle.write(BUNDLE, document)
    status, output = verify(bundle)
    assert status == 1 and "caller_models is missing" in output and "files.fasta.sha256" in output


def test_download_prepares_a_run_without_internet_access(example, tmp_path):
    (tmp_path / "genes.gff3").write_text("genes\n")
    (tmp_path / "changed.bed").write_text("changed\n")
    handler = functools.partial(SimpleHTTPRequestHandler, directory=tmp_path)
    with ThreadingHTTPServer(("127.0.0.1", 0), handler) as server:
        Thread(target=server.serve_forever, daemon=True).start()
        url = f"http://127.0.0.1:{server.server_port}"
        run = example()
        source = {"version": "1", "license": "CC0"}
        run.definition["sources"] |= {
            "genes": source | {"file": "genes.gff3", "url": f"{url}/genes.gff3",
                               "checksum": f"sha256:{hashlib.sha256(b'genes' + bytes([10])).hexdigest()}"},
            "changed": source | {"file": "changed.bed", "url": f"{url}/changed.bed", "checksum": "md5:" + "0" * 32},
            "panel": source | {"file": "panel.txt", "note": "From the laboratory", "checksum": "md5:" + "0" * 32},
        }
        run.write("reference.json", run.definition)
        result = run.command("ont-reference", "download", check=False)
        server.shutdown()
    assert result.returncode == 1
    assert (run.path / "downloads/genes.gff3").read_text() == "genes\n"
    assert not (run.path / "downloads/changed.bed").exists()
    assert "changed.bed" in result.stderr and hashlib.md5(b"changed\n").hexdigest() in result.stderr
    assert "panel.txt" in result.stderr and "From the laboratory" in result.stderr
    assert "tiny.fa.gz" not in result.stderr


@pytest.mark.parametrize("algorithm, digest", [
    ("git-blob", "9926e6c9caa57a85ef90c39dc0ef6e29d53161b0"),
    ("s3-etag-1mib", "57e31b7c64f9aaf0bc6be54ab1722dbd-2"),
], ids=["git", "s3"])
def test_the_checksums_of_github_and_amazon_s3_are_understood(example, algorithm, digest):
    """Some publishers state no other. The expected values are from `git hash-object`, and from `split` and `md5sum`."""
    run = example()
    source = {"file": "panel.txt", "version": "1", "license": "CC0", "note": "Made up", "checksum": f"{algorithm}:{digest}"}
    run.write("reference.json", run.definition | {"sources": run.definition["sources"] | {"panel": source}})
    run.write("downloads/panel.txt", PANEL)
    assert "panel.txt is ready" in run.command("ont-reference", "download").stdout
    run.write("downloads/panel.txt", PANEL[1:])
    result = run.command("ont-reference", "download", check=False)
    assert result.returncode == 1 and f"not the published {digest}" in result.stderr
