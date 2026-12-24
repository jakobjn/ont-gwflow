"""What the optional graphs of a definition add to the plan of a reference release."""

import json
from pathlib import Path

import pytest

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
DEFINITION = json.loads((EXAMPLE / "reference.json").read_text())
GRAPH = {"checksum": "md5:" + "0123456789abcdef" * 2, "version": "1", "license": "MIT", "note": "Made up"}
SV_GRAPH = {"minigraph_gfa": GRAPH | {"file": "tiny.sv.gfa.gz"}}
VG_GRAPH = {"vg_graph": GRAPH | {"file": "tiny.gbz"}}
SECTION = {"contig_prefix": "GRCh38#0#"}
WITHOUT_GRAPH = {"fetch__fasta.c981ddd9", "minimap2__tiny_1", "bundle__tiny_1"}
SV_TASKS = {"fetch__minigraph_gfa.01234567", "minigraph__tiny_1"}
VG_TASKS = {"fetch__vg_graph.01234567", "vg__tiny_1"}


@pytest.fixture
def example(run_directory):
    """The example with placeholder images, more sources, and settings for the graphs named in `stages`."""
    def create(graphs, stages=("minigraph", "vg"), **changes):
        run = run_directory(EXAMPLE, files={"reference.json": DEFINITION | {"sources": DEFINITION["sources"] | graphs} | changes,
                                            **{f"downloads/{source['file']}": "" for source in graphs.values()}})
        image = run.placeholder_image()
        with (run.path / "site.toml").open("a") as site:
            for stage in stages:
                site.write(f'[resources.{stage}]\ncores = 1\nmemory = "1g"\nwalltime = "00:10:00"\n')
            site.write("[images]\n" + "".join(f'{name} = "{image}"\n' for name in ("fetch", "minimap2", *stages)))
        return run
    return create


@pytest.mark.parametrize("graphs, changes, stages, added", [
    ({}, {}, (), set()),
    (SV_GRAPH, {"minigraph": SECTION}, ("minigraph",), SV_TASKS),
    (VG_GRAPH, {}, ("vg",), VG_TASKS),
    (SV_GRAPH | VG_GRAPH, {"minigraph": SECTION}, ("minigraph", "vg"), SV_TASKS | VG_TASKS),
], ids=["none", "minigraph", "vg", "both"])
def test_each_graph_adds_its_file_and_its_index(example, graphs, changes, stages, added):
    """The settings for a graph that the definition lacks may stay in the site profile."""
    for settings in (stages, ("minigraph", "vg")):
        assert example(graphs, settings, **changes).plan() == dict.fromkeys(WITHOUT_GRAPH | added, "run")


def test_an_sv_graph_without_the_section_is_only_fetched(example):
    """The arm needs the index only for the projection."""
    assert example(SV_GRAPH).plan().keys() == WITHOUT_GRAPH | {"fetch__minigraph_gfa.01234567"}


@pytest.mark.parametrize("graphs, changes, message", [
    ({}, {"minigraph": SECTION}, "minigraph: needs the source minigraph_gfa"),
    (SV_GRAPH, {"minigraph": {}}, "contig_prefix is missing"),
    (SV_GRAPH | {"minigraph_xg": SV_GRAPH["minigraph_gfa"]}, {"minigraph": SECTION},
     "sources.minigraph_xg: the pipeline builds this file itself"),
    ({"vg_haplotypes": VG_GRAPH["vg_graph"]}, {}, "sources.vg_haplotypes: the pipeline builds this file itself"),
    (SV_GRAPH, {"minigraph": SECTION, "stages": ("vg",)}, "Provide resources for fetch, minimap2, minigraph, manifest, not"),
    (VG_GRAPH, {"stages": ("minigraph",)}, "Provide resources for fetch, minimap2, vg, manifest, not"),
    ({}, {"stages": ("surject",)}, "Provide resources for fetch, minimap2, manifest, not"),
])
def test_a_mistake_with_a_graph_is_reported(example, graphs, changes, message):
    status = example(graphs, **changes).gwflow("status", check=False)
    assert status.returncode and message in status.stderr
