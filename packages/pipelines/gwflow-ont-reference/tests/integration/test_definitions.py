"""What the definition for the human genome plans. Nothing is downloaded."""

import json
import re
from pathlib import Path

import pytest

PACKAGE = Path(__file__).resolve().parents[2]
DEFINITION = json.loads((PACKAGE / "definitions/GRCh38_GIABv3.json").read_text())
UNCONFIRMED = json.loads((PACKAGE / "definitions/unconfirmed.json").read_text())["sources"]
STAGES = ("minigraph", "vg", "locityper")


@pytest.fixture
def human(run_directory):
    """The example with the definition for the human genome, and more sources."""
    run = run_directory(PACKAGE / "example")
    image = run.placeholder_image()
    with (run.path / "site.toml").open("a") as site:
        for stage in STAGES:
            site.write(f'[resources.{stage}]\ncores = 1\nmemory = "1g"\nwalltime = "00:10:00"\n')
        site.write("[images]\n" + "".join(f'{name} = "{image}"\n' for name in ("fetch", "minimap2", *STAGES)))

    def define(**sources):
        run.write("reference.json", DEFINITION | {"sources": DEFINITION["sources"] | sources})
        return run
    return define


def planned(run):
    return {re.sub(r"\.[0-9a-f]{8}$", "", name) for name, action in run.plan().items() if action == "run"}


def test_the_human_genome_is_built_for_production_and_for_the_benchmark(human):
    builds = {name for name in planned(human()) if not name.startswith("fetch__")}
    assert builds == {"minimap2__fasta", "vg__vg_graph", "vg__loo_vg_graph", "vg_map__vg_graph", "vg_map__loo_vg_graph", "minigraph__minigraph_gfa",
                      "minigraph__loo_minigraph_gfa", "samples__leave_one_out", "windows__depth_regions", "bundle__GRCh38_GIABv3_1"}


def test_a_source_waits_until_it_is_confirmed(human):
    """Once the laboratory has chosen its loci, only the panels are new."""
    assert not DEFINITION["sources"].keys() & UNCONFIRMED.keys()
    for name, source in UNCONFIRMED.items():
        assert "checksum" not in source and source["unconfirmed"]
        status = human(**{name: source}).gwflow("status", check=False)
        assert status.returncode and f"sources.{name}: checksum is missing" in status.stderr

    first = planned(human())
    loci = {"file": "locityper_loci.bed", "checksum": "sha256:" + "0" * 64, "version": "1", "license": "Own work", "note": "Made up"}
    run = human(locityper_loci=loci)
    run.write("downloads/locityper_loci.bed", "")
    assert planned(run) - first == {"fetch__locityper_loci", "locityper_kmers__fasta", "locityper_db__pangenome_vcf",
                                    "locityper_db__loo_pangenome_vcf"}
