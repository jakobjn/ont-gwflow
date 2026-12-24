"""What a definition with an SV graph adds to the plan of a reference release."""

import json
from pathlib import Path

import pytest

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
DEFINITION = json.loads((EXAMPLE / "reference.json").read_text())
GRAPH = {"file": "tiny.sv.gfa.gz", "checksum": "md5:" + "0123456789abcdef" * 2, "version": "1", "license": "MIT", "note": "Made up"}
SOURCES = DEFINITION["sources"] | {"minigraph_gfa": GRAPH}
SECTION = {"contig_prefix": "GRCh38#0#"}
RESOURCES = '[resources.minigraph]\ncores = 1\nmemory = "1g"\nwalltime = "00:10:00"\n'
WITHOUT_GRAPH = {"fetch__fasta.c981ddd9", "minimap2__tiny_1", "bundle__tiny_1"}
WITH_GRAPH = WITHOUT_GRAPH | {"fetch__minigraph_gfa.01234567", "minigraph__tiny_1"}


@pytest.fixture
def example(run_directory):
    """The example with placeholder images, changes to its definition, and optional resources for the graph."""
    def create(resources=RESOURCES, **changes):
        run = run_directory(EXAMPLE, files={"reference.json": DEFINITION | changes, f"downloads/{GRAPH['file']}": ""})
        image = run.placeholder_image()
        with (run.path / "site.toml").open("a") as site:
            site.write(resources + "[images]\n" + "".join(f'{name} = "{image}"\n' for name in ("fetch", "minimap2", "minigraph")))
        return run
    return create


def test_a_graph_adds_its_file_and_its_index(example):
    run = example(sources=SOURCES, minigraph=SECTION)
    assert run.plan() == dict.fromkeys(WITH_GRAPH, "run")


def test_a_graph_without_the_section_is_only_fetched(example):
    """The arm needs the index only for the projection."""
    assert example(sources=SOURCES).plan().keys() == WITH_GRAPH - {"minigraph__tiny_1"}


@pytest.mark.parametrize("resources", [RESOURCES, ""])
def test_a_definition_without_a_graph_needs_no_setting_for_it(example, resources):
    assert example(resources).plan().keys() == WITHOUT_GRAPH


@pytest.mark.parametrize("changes, message", [
    ({"minigraph": SECTION}, "minigraph: needs the source minigraph_gfa"),
    ({"sources": SOURCES, "minigraph": {}}, "contig_prefix is missing"),
    ({"sources": SOURCES | {"minigraph_xg": GRAPH}, "minigraph": SECTION}, "sources.minigraph_xg: the pipeline builds this file itself"),
    ({"sources": SOURCES, "minigraph": SECTION, "resources": ""}, "Provide resources for fetch, minimap2, minigraph, manifest, not"),
])
def test_a_mistake_with_the_graph_is_reported(example, changes, message):
    status = example(**changes).gwflow("status", check=False)
    assert status.returncode and message in status.stderr
