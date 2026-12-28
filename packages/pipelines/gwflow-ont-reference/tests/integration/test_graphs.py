"""What the optional graphs of a definition add to the plan of a reference release."""

import json
import re
from pathlib import Path

import pytest

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
DEFINITION = json.loads((EXAMPLE / "reference.json").read_text())
GRAPH = {"checksum": "md5:" + "0123456789abcdef" * 2, "version": "1", "license": "MIT", "note": "Made up"}
SV_GRAPH = {"minigraph_gfa": GRAPH | {"file": "tiny.sv.gfa.gz"}}
VG_GRAPH = {"vg_graph": GRAPH | {"file": "tiny.gbz"}}
SECTION = {"contig_prefix": "GRCh38#0#"}
LOO = GRAPH | {"checksum": "md5:" + "76543210" * 4}
LOO_GRAPHS = {"loo_minigraph_gfa": LOO | {"file": "eval.sv.gfa.gz"}, "loo_vg_graph": LOO | {"file": "eval.gbz"}}
LOCI = {"locityper_loci": GRAPH | {"file": "loci.bed"}}
PANEL = LOCI | {"pangenome_vcf": GRAPH | {"file": "tiny.vcf.gz"}, "loo_pangenome_vcf": LOO | {"file": "eval.vcf.gz"}}
SYMPTOMS = {name: GRAPH | {"file": f"{name}.txt"} for name in ("hpo_json", "hpo_annotations", "mim2gene", "gene_names")}
LEAVE_ONE_OUT = {"samples": ["GRCh38", "HG00097"]}
WITHOUT_GRAPH = {"fetch__fasta", "minimap2__fasta", "bundle__tiny_1"}
SV_TASKS = {"fetch__minigraph_gfa", "minigraph__minigraph_gfa"}
VG_TASKS = {"fetch__vg_graph", "vg__vg_graph", "vg_map__vg_graph", "vg_split__vg_graph"}
LOO_TASKS = {"fetch__loo_minigraph_gfa", "minigraph__loo_minigraph_gfa", "fetch__loo_vg_graph", "vg__loo_vg_graph",
             "vg_map__loo_vg_graph", "vg_split__loo_vg_graph", "samples__leave_one_out"}
# The panels share the k-mers of the genome.
PANEL_TASKS = {"fetch__locityper_loci", "fetch__pangenome_vcf", "fetch__loo_pangenome_vcf", "locityper_kmers__fasta",
               "locityper_db__pangenome_vcf", "locityper_db__loo_pangenome_vcf", "samples__leave_one_out"}

SYMPTOM_TASKS = {"fetch__hpo_json", "fetch__hpo_annotations", "fetch__mim2gene", "fetch__gene_names", "svanna_similarity__hpo_json"}
WITHOUT_DISEASES = {name: source for name, source in SYMPTOMS.items() if name != "mim2gene"}


@pytest.fixture
def example(run_directory):
    """The example with placeholder images, more sources, and settings for the graphs named in `stages`."""
    def create(graphs, stages=("minigraph", "vg", "locityper", "svanna"), **changes):
        if "vg" in stages:
            stages = (*stages, "vg_split")
        run = run_directory(EXAMPLE, files={"reference.json": DEFINITION | {"sources": DEFINITION["sources"] | graphs} | changes,
                                            **{f"downloads/{source['file']}": "" for source in graphs.values()}})
        image = run.placeholder_image()
        with (run.path / "site.toml").open("a") as site:
            for stage in stages:
                site.write(f'[resources.{stage}]\ncores = 1\nmemory = "1g"\nwalltime = "00:10:00"\n')
            site.write("[images]\n" + "".join(f'{name} = "{image}"\n' for name in ("fetch", "minimap2", *stages)))
        return run
    return create


def planned(run):
    """The Tasks to run, without the digests in their keys."""
    return {re.sub(r"\.[0-9a-f]{8}$", "", name) for name, action in run.plan().items() if action == "run"}


@pytest.mark.parametrize("graphs, changes, stages, added", [
    ({}, {}, (), set()),
    (SV_GRAPH, {"minigraph": SECTION}, ("minigraph",), SV_TASKS),
    (VG_GRAPH, {}, ("vg",), VG_TASKS),
    (SV_GRAPH | VG_GRAPH, {"minigraph": SECTION}, ("minigraph", "vg"), SV_TASKS | VG_TASKS),
    (SV_GRAPH | VG_GRAPH | LOO_GRAPHS, {"minigraph": SECTION, "leave_one_out": LEAVE_ONE_OUT}, ("minigraph", "vg"),
     SV_TASKS | VG_TASKS | LOO_TASKS),
    (LOO_GRAPHS, {"minigraph": SECTION, "leave_one_out": LEAVE_ONE_OUT}, ("minigraph", "vg"), LOO_TASKS),
    (PANEL, {"leave_one_out": LEAVE_ONE_OUT}, ("locityper",), PANEL_TASKS),
    (SYMPTOMS, {}, ("svanna",), SYMPTOM_TASKS),
    (WITHOUT_DISEASES, {}, (), SYMPTOM_TASKS - {"fetch__mim2gene", "svanna_similarity__hpo_json"}),
], ids=["none", "minigraph", "vg", "both", "leave-one-out", "only leave-one-out", "panel", "symptoms", "symptoms without the diseases"])
def test_each_graph_adds_its_file_and_its_index(example, graphs, changes, stages, added):
    """The settings for a graph that the definition lacks may stay in the site profile."""
    for settings in (stages, ("minigraph", "vg", "locityper", "svanna")):
        assert planned(example(graphs, settings, **changes)) == WITHOUT_GRAPH | added


def test_an_sv_graph_without_the_section_is_only_fetched(example):
    """The arm needs the index only for the projection."""
    assert planned(example(SV_GRAPH)) == WITHOUT_GRAPH | {"fetch__minigraph_gfa"}


def test_a_release_with_another_graph_keeps_the_genome_and_the_other_graph(example):
    run = example(SV_GRAPH | VG_GRAPH, minigraph=SECTION)
    first = run.plan()
    newer = VG_GRAPH["vg_graph"] | {"file": "tiny.gbz", "checksum": "md5:" + "76543210" * 4}
    run.write("reference.json", DEFINITION | {"release": "tiny_2", "minigraph": SECTION,
                                              "sources": DEFINITION["sources"] | SV_GRAPH | {"vg_graph": newer}})
    added = run.plan().keys() - first.keys()
    assert {name.partition(".")[0] for name in added} == {"fetch__vg_graph", "vg__vg_graph", "vg_map__vg_graph", "vg_split__vg_graph", "bundle__tiny_2"}


@pytest.mark.parametrize("graphs, changes, message", [
    ({}, {"minigraph": SECTION}, "minigraph: needs the source minigraph_gfa or loo_minigraph_gfa"),
    (SV_GRAPH, {"minigraph": {}}, "contig_prefix is missing"),
    (SV_GRAPH | {"minigraph_xg": SV_GRAPH["minigraph_gfa"]}, {"minigraph": SECTION},
     "sources.minigraph_xg: the pipeline builds this file itself"),
    ({"vg_graph_chr1": VG_GRAPH["vg_graph"]}, {}, "sources.vg_graph_chr1: the pipeline builds this file itself"),
    ({"vg_haplotypes": VG_GRAPH["vg_graph"]}, {}, "sources.vg_haplotypes: the pipeline builds this file itself"),
    (LOCI, {}, "locityper_loci: needs the source pangenome_vcf or loo_pangenome_vcf"),
    (LOCI | {"locityper_db": GRAPH | {"file": "db.tar"}}, {}, "sources.locityper_db: the pipeline builds this file itself"),
    ({"loo_vg_haplotypes": LOO | {"file": "a.hapl"}}, {}, "sources.loo_vg_haplotypes: the pipeline builds this file itself"),
    (SV_GRAPH, {"minigraph": SECTION, "stages": ("vg",)}, "Provide resources for fetch, minimap2, minigraph, manifest, not"),
    (VG_GRAPH, {"stages": ("minigraph",)}, "Provide resources for fetch, minimap2, vg, vg_split, manifest, not"),
    ({"mim2gene": SYMPTOMS["mim2gene"], "hpo_json": SYMPTOMS["hpo_json"]}, {}, "sources.mim2gene: needs the sources hpo_annotations and gene_names too"),
    ({"svanna_similarity": GRAPH | {"file": "table.csv.gz"}}, {}, "sources.svanna_similarity: the pipeline builds this file itself"),
    (SYMPTOMS, {"stages": ("vg",)}, "Provide resources for fetch, minimap2, svanna, manifest, not"),
    ({}, {"stages": ("surject",)}, "Provide resources for fetch, minimap2, manifest, not"),
])
def test_a_mistake_with_a_graph_is_reported(example, graphs, changes, message):
    status = example(graphs, **changes).gwflow("status", check=False)
    assert status.returncode and message in status.stderr
