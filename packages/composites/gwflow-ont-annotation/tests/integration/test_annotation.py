"""Which tools run, what the result says about one that does not, and what all of them together say about a few variants of one sample."""

import json
from pathlib import Path

import annotation_files as genome
import annotsv_files
import exomiser_files
import integrated_files as files
import pytest
import svanna_files
from collection_files import FIRST, clinvar, colors, database, gnomad
from containers import without_network
from gwflow_ont_ranked_candidates import CANDIDATE_SCHEMA, RANKING_SCHEMA
from gwflow_ont_samples import schema_problems
from integrated_files import deletion, record
from svanna_files import SEIZURE

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
PROFILE = (EXAMPLE / "profile.toml").read_text()
ANNOTATION = "annotation__S1.A3"
TOOLS = "vep", "known_variants", "annotsv", "exomiser", "svanna"
CHILDREN = *TOOLS, "candidate_ranking"
PACKAGES = {child: f"gwflow-ont-{child.replace('_', '-')}" for child in CHILDREN}
# The tools whose databases are too large for a test. A program with invented scores takes the place of each.
STAND_INS = {"exomiser"}
GENOME = {"fasta": "genome.fa", "fai": "genome.fa.fai"}
SMALL = GENOME | {"genes_gff3": "genes.gff3.gz", "colorsdb_small_vcf": "colorsdb_small.vcf.gz", "gnomad_small_vcf": "gnomad_small.vcf.gz", "clinvar_vcf": "clinvar.vcf.gz", "hpo_terms": "hp.obo",
                  "hpo_genes": "phenotype_to_genes.txt"}
SVANNA = {"svanna_db": "svanna.zip", "svanna_similarity": "similarity.csv.gz", "hpo_json": "hp.json", "hpo_annotations": "phenotype.hpoa", "mim2gene": "mim2gene_medgen", "gene_names": "hgnc.txt"}
LARGE = {"annotsv_annotations": "annotsv.tar.gz", "exomiser_hg38": "exomiser_genome.zip", "exomiser_phenotype": "exomiser_phenotype.zip"} | SVANNA
RESOURCES = "".join(f'[resources.{tool}]\nmemory = "1g"\nwalltime = "00:10:00"\n' for tool in ("annotsv", "exomiser", "svanna"))
OFF = "The science profile of this pipeline switches this tool off."

FRAMESHIFT = genome.coding_place(10_000, 400, 1)
MISSENSE = genome.coding_place(10_000, 300, 2)
RECORDS = [record("chr1", 900, name="no_gene"), record("chr1", MISSENSE, "C>A", "0|1:900", name="missense"), record("chr1", FRAMESHIFT, "GC>G", "1|0:900", tier="check", name="frameshift"),
           deletion("chr1", 38_000, 59_000, name="whole_gene")]


def switched(on=(), off=()):
    text = PROFILE + RESOURCES
    for tools, before, after in ((on, "false", "true"), (off, "true", "false")):
        for tool in tools:
            assert f"with_{tool} = {before}" in text
            text = text.replace(f"with_{tool} = {before}", f"with_{tool} = {after}")
    return text


def with_images(profile, paths):
    return profile + "[images]\n" + "".join(f'{child} = "{path}"\n' for child, path in paths.items())


ALL = switched(on=("annotsv", "exomiser", "svanna"))


@pytest.mark.parametrize("profile, references, tools", [
    (ALL, SMALL | LARGE, {*TOOLS}),
    (switched(), SMALL | LARGE, {"vep", "known_variants"}),
    *((ALL.replace(f"with_{tool} = true", f"with_{tool} = false"), SMALL | LARGE, {*TOOLS} - {tool}) for tool in TOOLS),
    (ALL, SMALL, {"vep", "known_variants"}),
    (ALL, SMALL | LARGE | {"svanna_similarity": None}, {*TOOLS} - {"svanna"}),
    (ALL, GENOME, set()),
], ids=["everything", "as in the science profile", *(f"without {tool}" for tool in TOOLS), "without the large databases", "without the table of related symptoms", "only a genome"])
def test_the_ranking_waits_for_every_tool_that_runs(run_directory, profile, references, tools):
    run = run_directory(EXAMPLE, files={"references.json": references} | dict.fromkeys(filter(None, references.values()), ""))
    run.write("profile.toml", with_images(profile, dict.fromkeys(CHILDREN, run.placeholder_image())))
    assert run.plan() == dict.fromkeys({ANNOTATION, *(f"{ANNOTATION}/{child}" for child in (*tools, "candidate_ranking"))}, "run")
    dependencies = run.dependencies()
    assert dependencies[f"{ANNOTATION}/candidate_ranking"] == {f"{ANNOTATION}/{tool}" for tool in tools}


class Result:
    def __init__(self, run):
        directory = run.results / "S1/A3/annotation/candidate_ranking"
        self.ranking = json.loads((directory / "ranking.json").read_text())
        self.candidates = {candidate["id"]: candidate for candidate in files.json_lines(directory / "candidates.jsonl")}
        assert schema_problems(self.ranking, RANKING_SCHEMA) + [problem for candidate in self.candidates.values() for problem in schema_problems(candidate, CANDIDATE_SCHEMA)] == []
        self.tools = {tool["tool"]: tool for tool in self.ranking["tools"]}

    def rules(self, name):
        return {reason["rule"] for reason in self.candidates[name]["reasons"]}


def test_every_tool_says_something_about_the_same_variant_and_none_has_a_network(run_directory, runtime_image, stand_in, tmp_path):
    images, env = {}, {}
    for child, package in PACKAGES.items():
        if child in STAND_INS:
            images[child], env = stand_in(package)
        else:
            images[child] = runtime_image(package)
    env["PATH"], networks = without_network(tmp_path)
    published = svanna_files.files(images["svanna"])
    fasta, fai = genome.fasta()
    content = {
        "genome.fa": fasta, "genome.fa.fai": fai, "genes.gff3.gz": genome.genes_gff3(), "hp.obo": genome.hpo_terms(), "phenotype_to_genes.txt": genome.hpo_genes(),
        "colorsdb_small.vcf.gz": database(colors(*FIRST, 2), colors("chr1", MISSENSE, "C", "A", 3)), "gnomad_small.vcf.gz": database(gnomad(*FIRST, 1, 152_000), gnomad("chr1", MISSENSE, "C", "A", 5, 152_000)),
        "clinvar.vcf.gz": database(clinvar("1", FRAMESHIFT, "501", "GC", "G", "Pathogenic"), contigs={"1": None}), "annotsv.tar.gz": annotsv_files.archive(), "exomiser_genome.zip": exomiser_files.genome(),
        "exomiser_phenotype.zip": exomiser_files.phenotype(), "svanna.zip": published["database"], "similarity.csv.gz": svanna_files.similarity(images["svanna"]), "hp.json": published["terms"], "phenotype.hpoa": published["diseases"],
        "mim2gene_medgen": published["disease_genes"], "hgnc.txt": published["gene_names"], "integrated.vcf.gz": files.callset(RECORDS), "findings.json": files.findings(), "genes.tsv": files.genes(genome.GENES_OF_CALLSET),
        "referral.json": {"hpo_terms": [SEIZURE], "gene_panel": None}}
    sources = {name: {"version": f"invented {name}"} for name in SMALL | LARGE if name != "svanna_similarity"}
    run = run_directory(EXAMPLE, files=content | {"references.json": SMALL | LARGE | {"sources": sources}, "profile.toml": with_images(ALL, images)}, env=env, cores=2, memory="4g")
    run.run()
    run.wait()
    result = Result(run)
    assert {name: (tool["ran"], tool["why_not"]) for name, tool in result.tools.items()} == dict.fromkeys(TOOLS, (True, None))
    # VEP has three jobs. The first program of each job finds no network but its own.
    interfaces = networks.read_text().split()
    assert len(interfaces) == 3 + 5 and {*interfaces} == {"lo"}

    missense = result.candidates["missense"]
    names = [(effect["hgvsc"], effect["hgvsp"], effect["choice"]) for gene in missense["genes"] for effect in gene["transcripts"]]
    assert names == [("c.899C>A", "p.(Ala300Asp)", "mane_select")]
    frequencies = {entry["database"]: (entry["reads"], entry["state"], entry["count"], entry["number"]) for entry in missense["frequencies"]}
    assert frequencies["colorsdb_small_vcf"] == ("long", "found", 3, 2854) and frequencies["gnomad_small_vcf"] == ("short", "found", 5, 152_000)
    assert {"consequence", "hpo_gene", "other_copy", "exomiser_top"} <= result.rules("missense")
    assert {"consequence", "clinvar_pathogenic", "check"} <= result.rules("frameshift")
    assert {"consequence", "svanna_top"} <= result.rules("whole_gene") and "hpo_gene" not in result.rules("whole_gene")
    states = {name: {tool["tool"]: tool["state"] for tool in result.candidates[name]["tools"]} for name in ("missense", "whole_gene")}
    assert (states["missense"]["annotsv"], states["missense"]["svanna"], states["whole_gene"]["annotsv"]) == ("not_given", "not_given", "annotated")
    assert "no_gene" not in result.candidates and result.ranking["not_ranked"]["no_gene"] == 1

    versions = {(entry["name"], entry["used_by"]): (entry["version"], entry["used"]) for entry in result.ranking["databases"]}
    assert versions["exomiser_hg38", "exomiser"] == ("invented exomiser_hg38", True) and versions["svanna_similarity", "svanna"] == ("Made by the reference pipeline", True)
    assert versions["gnomad_sv_vcf", "known_variants"] == (None, False)

    # Corrected symptoms repeat only what reads them, and not the hour of VEP.
    run.write("referral.json", {"hpo_terms": [SEIZURE], "gene_panel": "epilepsy"})
    again = {f"{ANNOTATION}/{child}" for child in ("exomiser", "svanna", "candidate_ranking")}
    assert {name for name, action in run.plan().items() if action != "reuse"} == {ANNOTATION, *again}


def test_a_result_without_any_tool_says_why_and_still_lists_the_candidates(run_directory, runtime_image):
    profile = with_images(switched(off=("vep",)), {"candidate_ranking": runtime_image(PACKAGES["candidate_ranking"])})
    run = run_directory(EXAMPLE, files={"references.json": GENOME, "profile.toml": profile, "integrated.vcf.gz": files.callset(RECORDS)})
    run.run()
    run.wait()
    result = Result(run)
    reasons = {name: tool["why_not"] for name, tool in result.tools.items()}
    assert reasons.pop("known_variants").startswith("The reference bundle has none of the collections of variants: colorsdb_small_vcf, ")
    assert reasons == {"vep": OFF, "annotsv": f"{OFF} Nobody states a license for its annotations, which have data of OMIM and other databases.",
                       "exomiser": f"{OFF} Some of the scores in its data are for non-commercial or research use only.",
                       "svanna": f"{OFF} Its license allows only non-commercial use, and says that nobody should rely on it for a diagnosis."}
    assert {entry["name"] for entry in result.ranking["not_used"] if entry["what"] == "tool"} == {*TOOLS}
    # A large variant in a gene is a candidate without any tool. Nobody knows the effect of the small ones, and the result says so.
    assert result.rules("whole_gene") == {"effect_unknown", "structural_in_gene"} and [*result.candidates] == ["whole_gene"]
    assert result.ranking["not_ranked"] == {"no_effect": 0, "no_gene": 0, "effect_unknown": 3}
