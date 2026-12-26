"""Which modules run, what blocks what follows, and what the results say about a module that does not run."""

import json
from pathlib import Path

import pytest
import synthetic_graph as graph
import synthetic_methylation as methylation
import synthetic_panel as panel
import synthetic_rccx as rccx
import synthetic_rearrangements as rearrangements
import synthetic_repeats as expansions
from gwflow_ont_module_result import MODULE_RESULT_SCHEMA, broken_rules
from gwflow_ont_samples import schema_problems
from in_image import in_image

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
PROFILE = (EXAMPLE / "profile.toml").read_text()
WORKFLOW = (EXAMPLE / "workflow.py").read_text()
CHILDREN = "locityper", "parakit", "mitoscope", "homozygosity", "repeats", "severus", "modkit", "unassessed"
WITH_FILES_IN_THE_EXAMPLE = {"mitoscope", "homozygosity", "unassessed"}
MODULES = "modules__S1.A3"
KMERS = {"MT.kmc_pre": b"unused", "MT.kmc_suf": b"unused"}
# Planning reads the loci of the panel, the repeats, and the regions, and nothing else of these files.
PANEL = {"loci.bed": "chr1\t6250\t11250\tHLA-A\n", "counts.jf": b"unused", "database.tar": b"unused"}
LISTS = {"catalogue.json": [{"id": "HD_HTT", "gene": "HTT", "chrom": "chr1", "start_hg38": 5000, "stop_hg38": 5057}], "repeats.bed": "chr1\t70000\t70100\n",
         "regions.tsv": "Chromosome\tStart\tEnd\tMethylated_allele\tName\tReference\nchr1\t8000\t12000\tMaternal\tSNURF\tAda,Ben,Cy\n"}
WITH_PANEL = WORKFLOW.replace('"genome.fa.fai", ', '"genome.fa.fai", locityper_loci="loci.bed", locityper_kmers="counts.jf", locityper_db="database.tar", ')
FILES_OF_LISTS = """"genome.fa.fai", strchive_loci="catalogue.json", tandem_repeats_bed="repeats.bed", imprinted_regions="regions.tsv",
                                    versions={"strchive_loci": "STRchive v0.0.0", "imprinted_regions": "PatMat v0.0.0"}, """
WITH_LISTS = WORKFLOW.replace('"genome.fa.fai", ', FILES_OF_LISTS)
FILES_OF_PARAKIT = '"genome.fa.fai", parakit_graph="graph.gfa", parakit_nodes="nodes.tsv", parakit_config="config.json", parakit_clinvar="clinvar.tsv", '
WITH_PARAKIT = WORKFLOW.replace('"genome.fa.fai", ', FILES_OF_PARAKIT)
WITH_EVERYTHING = WITH_PANEL.replace('"genome.fa.fai", ', FILES_OF_LISTS).replace('"genome.fa.fai", ', FILES_OF_PARAKIT)


def resources(*modules):
    """One core for each. Parakit always has one, so it takes no number."""
    tables = []
    for module in modules:
        cores = "" if module == "parakit" else "cores = 1\n"
        tables.append(f'[resources.{module}]\n{cores}memory = "1g"\nwalltime = "00:10:00"\n\n')
    return "".join(tables)


RESOURCES = resources("locityper", "parakit", "repeats", "severus", "modkit")


def without(*modules, text=PROFILE):
    for module in modules:
        assert f"with_{module} = true" in text
        text = text.replace(f"with_{module} = true", f"with_{module} = false")
    return text


def with_repeats(*names, text=PROFILE):
    assert "loci = []" in text
    return text.replace("loci = []", f"loci = {json.dumps(names)}")


# As in a laboratory that has chosen a repeat, and that uses modkit for research
EVERYTHING = with_repeats("HD_HTT").replace("with_modkit = false", "with_modkit = true")


def images(paths):
    return "\n[images]\n" + "".join(f'{child} = "{path}"\n' for child, path in paths.items())


@pytest.mark.parametrize("profile, workflow, children", [
    (EVERYTHING, WITH_EVERYTHING, {*CHILDREN}),
    (PROFILE, WITH_EVERYTHING, {*CHILDREN} - {"repeats", "modkit"}),
    (without("repeats", "severus", text=EVERYTHING), WITH_EVERYTHING, {*CHILDREN} - {"repeats", "severus"}),
    (PROFILE, WORKFLOW, WITH_FILES_IN_THE_EXAMPLE),
    (PROFILE, WITH_PANEL, {"locityper", *WITH_FILES_IN_THE_EXAMPLE}),
    (without("locityper"), WITH_PANEL, {"mitoscope", "homozygosity", "unassessed"}),
    (without("mitoscope"), WITH_PANEL, {"locityper", "homozygosity", "unassessed"}),
    (without("homozygosity"), WITH_PANEL, {"locityper", "mitoscope", "unassessed"}),
    (PROFILE, WITH_PARAKIT, {"parakit", "mitoscope", "homozygosity", "unassessed"}),
    (without("parakit"), WITH_PARAKIT, {"mitoscope", "homozygosity", "unassessed"}),
    (PROFILE, WITH_PANEL.replace(', mitoscope_kmers_suf="MT.kmc_suf"', ""), {"locityper", "homozygosity", "unassessed"}),
], ids=["everything", "no chosen repeats, and no modkit", "without repeats and Severus", "without files", "with a panel", "without Locityper", "without MitoScope",
        "without homozygosity", "with the graph of Parakit", "without Parakit", "without the k-mers of MitoScope"])
def test_everything_after_the_modules_waits_for_each_of_them(run_directory, profile, workflow, children):
    """The composite is complete only with all its children. So a module that crashes stops what takes a result from it."""
    assert len({WORKFLOW, WITH_PANEL, WITH_PARAKIT, WITH_LISTS, WITH_EVERYTHING}) == 5
    run = run_directory(EXAMPLE, files={"workflow.py": workflow} | KMERS | PANEL | LISTS | rccx.graph_files())
    run.write("profile.toml", RESOURCES + profile + images(dict.fromkeys(CHILDREN, run.placeholder_image())))
    assert run.plan() == dict.fromkeys({MODULES} | {f"{MODULES}/{child}" for child in children}, "run")
    assert run.dependencies()[MODULES] == {f"{MODULES}/{child}" for child in children}


def test_a_module_that_does_not_run_says_so_for_each_locus(run_directory, runtime_image):
    profile = without("homozygosity") + images({child: runtime_image(f"gwflow-ont-{child}") for child in WITH_FILES_IN_THE_EXAMPLE})
    run = run_directory(EXAMPLE, files={"workflow.py": WORKFLOW.replace(', mitoscope_kmers_suf="MT.kmc_suf"', ""), "profile.toml": profile} | KMERS)
    run.run()
    run.wait()
    found = {path.stem: json.loads(path.read_text()) for path in (run.results / "S1/A3/modules/unassessed").glob("*.json") if path.stem != "versions"}
    assert found.keys() == {*CHILDREN, "never_assessed"} - {"unassessed"}
    for name, document in found.items():
        assert schema_problems(document, MODULE_RESULT_SCHEMA) + broken_rules(document) == [] and (document["module"], document["sample"]) == (name, "S1")
        assert document["loci"] and all(locus["state"] == "not_assessed" for locus in document["loci"])
    reasons = {name: {tuple(locus["not_assessed"].values()) for locus in document["loci"]} for name, document in found.items()}
    assert reasons["locityper"] == {("switched_off", "The reference bundle has no locityper_loci.")}
    assert reasons["parakit"] == {("switched_off", "The reference bundle has no parakit_graph.")}
    assert reasons["mitoscope"] == {("switched_off", "The reference bundle has no mitoscope_kmers_suf.")}
    assert reasons["homozygosity"] == {("switched_off", "The science profile of this pipeline switches this module off.")}
    assert reasons["severus"] == {("switched_off", "The reference bundle has no tandem_repeats_bed.")}
    (cause, reason), = reasons["never_assessed"]
    assert cause == "always" and "nearly the same" in reason
    assert [locus["name"] for locus in found["never_assessed"]["loci"]] == ["SMN1_SMN2", "PMS2", "GBA1"]


def test_a_module_that_does_not_run_names_the_loci_that_nobody_judged(run_directory, runtime_image):
    """As far as they are known: the repeats that a laboratory has chosen, and the regions of the list."""
    profile = without("mitoscope", "homozygosity", "repeats", "severus", text=with_repeats("HD_HTT")) + images({"unassessed": runtime_image("gwflow-ont-unassessed")})
    run = run_directory(EXAMPLE, files={"workflow.py": WITH_LISTS, "profile.toml": profile} | KMERS | LISTS)
    run.run()
    run.wait()
    everything = {name: json.loads((run.results / f"S1/A3/modules/unassessed/{name}.json").read_text())["loci"] for name in [*CHILDREN[:-1], "never_assessed"]}
    found = {name: everything[name] for name in ("repeats", "severus", "modkit")}
    assert {name: [locus["name"] for locus in loci] for name, loci in found.items()} == {
        "repeats": ["HD_HTT"], "severus": ["inversions", "translocations", "complex"], "modkit": ["SNURF_chr1_8001"]}
    assert "STRchive v0.0.0" in found["repeats"][0]["title"]
    assert "allows its use for research only" in found["modkit"][0]["not_assessed"]["reason"]
    # Where a module has the last word about a class of variants, also if it did not run. A module whose regions are whole chromosomes must not take over every variant there.
    assert {(module, locus["name"]): locus["decides"] for module, loci in everything.items() for locus in loci if locus["decides"]} == {
        ("mitoscope", "small_variants"): ["small"], ("mitoscope", "large_deletions"): ["structural"], ("mitoscope", "origin"): ["small", "structural"],
        ("parakit", "known_variants"): ["small"], ("parakit", "fusions"): ["structural", "copy_number"], ("repeats", "HD_HTT"): ["small", "structural"],
        **{("never_assessed", name): ["small", "structural", "copy_number"] for name in ("SMN1_SMN2", "PMS2", "GBA1")}}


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


@pytest.fixture
def judge(run_directory, runtime_image):
    """Run one module on files of its own, beside the module that writes the results of the others. Return its loci by name."""
    def judge(module, files, profile, contigs, untagged="alignment"):
        alone = without(*({"mitoscope", "homozygosity", "repeats", "severus"} - {module}), text=profile)
        workflow = WITH_LISTS.replace('{"chr1": 2_000_000, "chr2": 2_000_000, "chrM": 16_569}', repr(contigs))
        workflow = workflow.replace('untagged_alignment=AlignedSample("S1.A3", "alignment.bam", "alignment.bam.bai")',
                                    f'untagged_alignment=AlignedSample("S1.A3", "{untagged}.bam", "{untagged}.bam.bai")')
        assert repr(contigs) in workflow and f'"{untagged}.bam"' in workflow
        run = run_directory(EXAMPLE, cores=2, files=KMERS | LISTS | files | {"workflow.py": workflow, "profile.toml": resources(module) + alone + images(
            {module: runtime_image(f"gwflow-ont-{module}"), "unassessed": runtime_image("gwflow-ont-unassessed")})})
        run.run()
        run.wait()
        document = json.loads((run.results / f"S1/A3/modules/{module}/result.json").read_text())
        assert schema_problems(document, MODULE_RESULT_SCHEMA) + broken_rules(document) == [] and document["module"] == module
        return {locus["name"]: locus for locus in document["loci"]}
    return judge


def test_the_repeats_get_the_choice_of_the_laboratory_and_the_version_of_the_catalogue(judge, runtime_image, tmp_path):
    person = {"ONE_GENE1": expansions.Repeat("chr4", ("CAG" * 17, "CAG" * 42)), "TWO_GENE2": expansions.Repeat("chr9", ("CAG" * 17, "CAG" * 22))}
    files = expansions.write_files(runtime_image("gwflow-ont-minimap2"), tmp_path, person)
    loci = judge("repeats", files, with_repeats("ONE_GENE1"), {"chr4": 20_000, "chr9": 20_000})
    assert loci.keys() == {"ONE_GENE1"} and "STRchive v0.0.0" in loci["ONE_GENE1"]["title"]
    assert [finding["kind"] for finding in loci["ONE_GENE1"]["findings"]] == ["repeat_length"]


def test_severus_gets_the_reads_without_haplotypes_and_the_phased_callset(judge, runtime_image, tmp_path):
    files = rearrangements.write_files(runtime_image("gwflow-ont-minimap2"), tmp_path, rearrangements.person(rearrangements.TRANSLOCATION))
    # A module that reads the other alignment fails.
    untagged = {name.replace("alignment", "untagged"): path for name, path in files.items() if name.startswith("alignment")}
    tagged = {"alignment.bam": b"damaged", "alignment.bam.bai": b"damaged"}
    contigs = {name: len(sequence) for name, sequence in rearrangements.GENOME.items()}
    loci = judge("severus", files | untagged | tagged, PROFILE, contigs, untagged="untagged")
    assert loci["translocations"]["state"] == "finding", loci
    finding, = loci["translocations"]["findings"]
    assert finding["details"]["tier"] == "check" and "The merged callset" in finding["summary"]


def test_modkit_gets_the_haplotypes_and_the_list_of_regions(judge, runtime_image, tmp_path):
    files = methylation.write_files(runtime_image("gwflow-ont-longphase"), tmp_path, ("chr11", "chr20"))
    loci = judge("modkit", files, PROFILE.replace("with_modkit = false", "with_modkit = true"), {name: 20_000 for name in ("chr11", "chr20")})
    states = {locus["genes"][0]: locus["state"] for locus in loci.values()}
    assert states == {"GENE11": "finding", "GENE20": "not_assessed"} and "PatMat v0.0.0" in loci["GENE11_chr11_8001"]["title"]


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
