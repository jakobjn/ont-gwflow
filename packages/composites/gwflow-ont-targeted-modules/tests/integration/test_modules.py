"""Which modules run, what blocks what follows, and what the results say about a module that does not run."""

import json
from pathlib import Path

import pytest
import synthetic_graph as graph
import synthetic_panel as panel
import synthetic_rccx as rccx
from gwflow_ont_module_result import MODULE_RESULT_SCHEMA, broken_rules
from gwflow_ont_samples import schema_problems
from in_image import in_image

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
PROFILE = (EXAMPLE / "profile.toml").read_text()
WORKFLOW = (EXAMPLE / "workflow.py").read_text()
CHILDREN = "locityper", "parakit", "mitoscope", "homozygosity", "unassessed"
MODULES = "modules__S1.A3"
KMERS = {"MT.kmc_pre": b"unused", "MT.kmc_suf": b"unused"}
# Planning reads the loci of the panel, and nothing else of it.
PANEL = {"loci.bed": "chr1\t6250\t11250\tHLA-A\n", "counts.jf": b"unused", "database.tar": b"unused"}
WITH_PANEL = WORKFLOW.replace('"genome.fa.fai", ', '"genome.fa.fai", locityper_loci="loci.bed", locityper_kmers="counts.jf", locityper_db="database.tar", ')
WITH_PARAKIT = WORKFLOW.replace('"genome.fa.fai", ', '"genome.fa.fai", parakit_graph="graph.gfa", parakit_nodes="nodes.tsv", parakit_config="config.json", parakit_clinvar="clinvar.tsv", ')
RESOURCES = """[resources.locityper]
cores = 1
memory = "1g"
walltime = "00:10:00"

[resources.parakit]
memory = "1g"
walltime = "00:10:00"

"""


def without(*modules):
    text = PROFILE
    for module in modules:
        assert f"with_{module} = true" in text
        text = text.replace(f"with_{module} = true", f"with_{module} = false")
    return text


def images(paths):
    return "\n[images]\n" + "".join(f'{child} = "{path}"\n' for child, path in paths.items())


@pytest.mark.parametrize("profile, workflow, children", [
    (PROFILE, WITH_PANEL, {*CHILDREN} - {"parakit"}),
    (PROFILE, WORKFLOW, {"mitoscope", "homozygosity", "unassessed"}),
    (without("locityper"), WITH_PANEL, {"mitoscope", "homozygosity", "unassessed"}),
    (without("mitoscope"), WITH_PANEL, {"locityper", "homozygosity", "unassessed"}),
    (without("homozygosity"), WITH_PANEL, {"locityper", "mitoscope", "unassessed"}),
    (PROFILE, WITH_PARAKIT, {"parakit", "mitoscope", "homozygosity", "unassessed"}),
    (without("parakit"), WITH_PARAKIT, {"mitoscope", "homozygosity", "unassessed"}),
    (PROFILE, WITH_PANEL.replace(', mitoscope_kmers_suf="MT.kmc_suf"', ""), {"locityper", "homozygosity", "unassessed"}),
], ids=["with a panel", "without a panel", "without Locityper", "without MitoScope", "without homozygosity", "with the graph of Parakit", "without Parakit",
        "without the k-mers of MitoScope"])
def test_everything_after_the_modules_waits_for_each_of_them(run_directory, profile, workflow, children):
    """The composite is complete only with all its children. So a module that crashes stops what takes a result from it."""
    assert WITH_PANEL != WORKFLOW != WITH_PARAKIT
    run = run_directory(EXAMPLE, files={"workflow.py": workflow} | KMERS | PANEL | rccx.graph_files())
    run.write("profile.toml", RESOURCES + profile + images(dict.fromkeys(CHILDREN, run.placeholder_image())))
    assert run.plan() == dict.fromkeys({MODULES} | {f"{MODULES}/{child}" for child in children}, "run")
    assert run.dependencies()[MODULES] == {f"{MODULES}/{child}" for child in children}


def test_a_module_that_does_not_run_says_so_for_each_locus(run_directory, runtime_image):
    profile = without("homozygosity") + images({child: runtime_image(f"gwflow-ont-{child}") for child in ("mitoscope", "homozygosity", "unassessed")})
    run = run_directory(EXAMPLE, files={"workflow.py": WORKFLOW.replace(', mitoscope_kmers_suf="MT.kmc_suf"', ""), "profile.toml": profile} | KMERS)
    run.run()
    run.wait()
    found = {path.stem: json.loads(path.read_text()) for path in (run.results / "S1/A3/modules/unassessed").glob("*.json") if path.stem != "versions"}
    assert found.keys() == {"locityper", "parakit", "mitoscope", "homozygosity", "never_assessed"}
    for name, document in found.items():
        assert schema_problems(document, MODULE_RESULT_SCHEMA) + broken_rules(document) == [] and (document["module"], document["sample"]) == (name, "S1")
        assert document["loci"] and all(locus["state"] == "not_assessed" for locus in document["loci"])
    reasons = {name: {tuple(locus["not_assessed"].values()) for locus in document["loci"]} for name, document in found.items()}
    assert reasons["locityper"] == {("switched_off", "The reference bundle has no locityper_loci.")}
    assert reasons["parakit"] == {("switched_off", "The reference bundle has no parakit_graph.")}
    assert reasons["mitoscope"] == {("switched_off", "The reference bundle has no mitoscope_kmers_suf.")}
    assert reasons["homozygosity"] == {("switched_off", "The science profile of this pipeline switches this module off.")}
    (cause, reason), = reasons["never_assessed"]
    assert cause == "always" and "nearly the same" in reason
    assert [locus["name"] for locus in found["never_assessed"]["loci"]] == ["SMN1_SMN2", "PMS2", "GBA1"]


def test_locityper_gets_the_files_of_the_sample_and_of_the_panel(run_directory, runtime_image, tmp_path):
    """This module does not run in the example. It needs a panel, which its own package builds."""
    image = runtime_image("gwflow-ont-locityper")
    genome = panel.genome(30_000)
    (tmp_path / "genome.fa").write_text(panel.fasta(genome))
    (tmp_path / "reads.fq").write_text(panel.reads("S1", [("A", 1), ("B", 2)], genome, depth=8, length=3000))
    in_image(image, tmp_path, "samtools faidx genome.fa\nbgzip > pangenome.vcf.gz", input=graph.vcf())
    in_image(image, tmp_path, "minimap2 -ax lr:hq genome.fa reads.fq 2> /dev/null | samtools sort --no-PG -o alignment.bam -\nsamtools index alignment.bam")
    build = """from gwflow_ont_locityper import Pangenome, Resources, kmer_counts, locus_database

options = {"resources": Resources(1, "1g", "00:10:00"), "image": profile["images"]["locityper"]}
counts = gwf.task(kmer_counts(fasta="genome.fa", **options), alias="count", key="panel", result_dir="count").outputs["counts"]
database = gwf.task(locus_database(pangenome=Pangenome("pangenome.vcf.gz", "genome.fa", "genome.fa.fai", counts), loci="loci.bed", **options),
                    alias="database", key="panel", result_dir="database").outputs["database"]
gwf.task(
"""
    workflow = WITH_PANEL.replace('"counts.jf"', "counts").replace('"database.tar"', "database").replace("gwf.task(\n", build, 1)
    profile = RESOURCES + without("mitoscope", "homozygosity").replace("chr17:72062001-76562000", "chr3:1-30000")
    files = {path.name: path for path in tmp_path.glob("*") if path.is_file()}
    run = run_directory(EXAMPLE, files=files | {"loci.bed": PANEL["loci.bed"], "workflow.py": workflow, "profile.toml": profile + images(
        {"locityper": image, "unassessed": runtime_image("gwflow-ont-unassessed")})})
    run.run()
    run.wait()
    locus, = json.loads((run.results / "S1/A3/modules/locityper/result.json").read_text())["loci"]
    assert locus["name"] == "HLA-A" and [finding["details"]["haplotypes"] for finding in locus["findings"]] == [["A.1", "B.2"]], locus


def test_parakit_gets_the_files_of_the_sample_and_of_the_graph(run_directory, runtime_image, tmp_path):
    """This module does not run in the example either."""
    image = runtime_image("gwflow-ont-parakit")
    (tmp_path / "reads.sam").write_text(rccx.reads("S1", [rccx.NORMAL, rccx.haplotype({0: 1, 26_500: 2})], depth=20))
    in_image(image, tmp_path, "samtools view --no-PG -bo alignment.bam reads.sam\nsamtools index alignment.bam")
    profile = RESOURCES + without("mitoscope", "homozygosity") + images({"parakit": image, "unassessed": runtime_image("gwflow-ont-unassessed")})
    alignment = {name: tmp_path / name for name in ("alignment.bam", "alignment.bam.bai")}
    run = run_directory(EXAMPLE, files=rccx.graph_files() | alignment | {"workflow.py": WITH_PARAKIT, "profile.toml": profile})
    run.run()
    run.wait()
    _, fusions = json.loads((run.results / "S1/A3/modules/parakit/result.json").read_text())["loci"]
    assert [finding["kind"] for finding in fusions["findings"]] == ["fusion"], fusions
