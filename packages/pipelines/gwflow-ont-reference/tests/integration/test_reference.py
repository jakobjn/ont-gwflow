"""What an operator can do with a reference release, up to the plan. `run_local.py` executes the example."""

import functools
import hashlib
import json
import shutil
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Thread

import pytest

PACKAGE = Path(__file__).resolve().parents[2]
EXAMPLE = PACKAGE / "example"
FIXTURE = PACKAGE.parents[2] / "fixtures/reference"
BUNDLE = "bundles/tiny_1/bundle.json"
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


def test_the_plan_fetches_indexes_and_writes_the_manifest(example):
    run = example()
    assert run.plan() == {"fetch__fasta.c981ddd9": "run", "minimap2__tiny_1": "run", "bundle__tiny_1": "run"}
    extra = run.definition["sources"]["fasta"] | {"file": "genes.gff3.gz", "decompress": False,
                                                  "checksum": "md5:" + "0123456789abcdef" * 2}
    run.write("reference.json", run.definition | {"sources": run.definition["sources"] | {"genes": extra}})
    run.write("downloads/genes.gff3.gz", "")
    assert run.plan().keys() - {"bundle__tiny_1", "minimap2__tiny_1"} == {"fetch__fasta.c981ddd9",
                                                                       "fetch__genes.01234567"}


def test_every_problem_of_a_definition_is_reported_at_once(example):
    fasta = {"file": "../tiny.fa", "decompress": True, "checksum": "c981", "version": "1", "license": "CC0"}
    run = example(release="a/b", sources={"fasta": fasta}, basecall_models=[], minimap2={"preset": "sr"}, extra=1)
    result = run.gwflow("status", check=False)
    assert result.returncode
    for problem in ("release", "sources.fasta.checksum", "sources.fasta.file", "basecall_models", "preset", "extra"):
        assert problem in result.stderr


@pytest.fixture
def with_graph(example):
    """The example with a graph for vg among its sources, and the settings for indexing it."""
    run = example()
    graph = {"file": "graph.gbz", "checksum": "md5:" + "0123456789abcdef" * 2, "version": "1", "license": "CC0", "note": "Synthetic"}
    run.write("reference.json", run.definition | {"sources": run.definition["sources"] | {"vg_graph": graph}})
    run.write("downloads/graph.gbz", "")
    run.site = (run.path / "site.toml").read_text()
    run.write("site.toml", f"{run.site}vg = {json.dumps(str(run.placeholder_image()))}\n"
                           '[resources.vg]\ncores = 2\nmemory = "1g"\nwalltime = "00:10:00"\n')
    return run


def test_a_graph_adds_one_indexing_task(example, with_graph):
    assert with_graph.plan() == example().plan() | {"fetch__vg_graph.01234567": "run", "vg__tiny_1": "run"}


def test_only_a_graph_needs_settings_for_vg(example, with_graph):
    settings = (with_graph.path / "site.toml").read_text()
    with_graph.write("site.toml", with_graph.site)
    assert "exactly fetch, minimap2, manifest, vg" in with_graph.gwflow("status", check=False).stderr
    run = example()
    run.write("site.toml", settings)
    assert "exactly fetch, minimap2, manifest, not" in run.gwflow("status", check=False).stderr


def test_the_pipeline_makes_the_haplotype_index_itself(example):
    run = example()
    run.write("reference.json", run.definition | {"sources": run.definition["sources"] | {
        "vg_haplotypes": run.definition["sources"]["fasta"]}})
    assert "sources.vg_haplotypes: the pipeline builds this file itself" in run.gwflow("status", check=False).stderr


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


def test_the_definition_for_the_human_genome_is_valid(example):
    run = example()
    shutil.copy(PACKAGE / "definitions/GRCh38_GIABv3.json", run.path / "reference.json")
    tasks = run.plan()
    assert set(tasks) == {"fetch__fasta.939ce190", "minimap2__GRCh38_GIABv3_1", "bundle__GRCh38_GIABv3_1"}

