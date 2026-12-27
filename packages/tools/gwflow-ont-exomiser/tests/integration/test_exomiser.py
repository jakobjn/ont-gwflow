"""What Exomiser gets and what becomes of its answer. A program of tests/stand_in stands in for it, because its data have 37 GB. The last two tests ask the real Exomiser."""

import json
import re
import shutil
import subprocess
from pathlib import Path

import exomiser_files
import integrated_files as files
import pytest
from containers import without_network
from exomiser_files import HEART, SEIZURE
from gwflow_ont_annotation_result import ANNOTATION_SCHEMA, LINE_SCHEMA
from gwflow_ont_samples import schema_problems
from integrated_files import deletion, depth_deletion, record, second_copy

ARCHIVES = "genome.zip", "phenotype.zip"
SMALL_CONTIG = "not_given", "The genes and databases of Exomiser are for chr1 to chr22, chrX, chrY, and chrM."
BREAKEND = "not_given", "Exomiser names no single end of a rearrangement among the variants that it judges."


class Sample:
    def __init__(self, directory):
        self.summary = json.loads((directory / "exomiser.json").read_text())
        self.lines = {line["id"]: line for line in files.json_lines(directory / "exomiser.jsonl.gz")}
        assert schema_problems(self.summary, ANNOTATION_SCHEMA) == [] and [problem for line in self.lines.values() for problem in schema_problems(line, LINE_SCHEMA)] == []
        self.left_out = {(entry["state"], entry["reason"]): entry["ids"] or entry["records"] for entry in self.summary["left_out"]}
        self.places = {name: {statement["gene_name"]: statement["value"] for statement in line["statements"]} for name, line in self.lines.items()}


@pytest.fixture
def judge(run_directory, stand_in, tmp_path):
    def judge(wait=True, terms=(SEIZURE,), others={}, real_image=None, **samples):
        """The run, and what the result says about each sample. A sample is its records, or a pair of them and the names of its archives."""
        path, judge.networks = without_network(tmp_path)
        image, env = (real_image, {}) if real_image else stand_in("gwflow-ont-exomiser")
        chosen = {sample: content if isinstance(content, tuple) else (content, ARCHIVES) for sample, content in samples.items()}
        given = {"unused": "unused", "samples.json": {sample: names for sample, (_, names) in chosen.items()}, "genome.zip": exomiser_files.genome(), "phenotype.zip": exomiser_files.phenotype()} | others
        for sample, (records, _) in chosen.items():
            given |= {f"{sample}/integrated.vcf.gz": files.callset(records), f"{sample}/referral.json": {"hpo_terms": [*terms], "gene_panel": None}}
        run = run_directory(Path(__file__).with_name("samples.py"), files=given, env=env | {"WORKFLOW_SIF": image, "PATH": path}, cores=2, memory="2g")
        run.run()
        if not wait:
            return run, None
        run.wait()
        return run, {sample: Sample(run.results / sample) for sample in chosen}
    return judge


def test_each_gene_of_a_variant_has_its_best_place(judge):
    records = [record("chr1", 900, name="no_gene"), record("chr1", 11_000, name="first", tier="check"), record("chr1", 12_000, name="second"), record("chr1", 13_000, name="does_not_count"),
               deletion("chr1", 45_000, 82_000, name="two_genes"), depth_deletion("chr1", 41_000, 42_000), record("chr1", 46_000, "N>N[chr2:900[", SVTYPE="BND", name="one_end"),
               record("chrX", 21_000, name="of_a_man", genotype="1", zygosity="hemizygous", copies="1"), record("chrM", 200, name="mito", zygosity="mitochondrial", copies="many"), record("chrUn_1", 100, name="unplaced")]
    _, found = judge(S1=records, S2=[second_copy("chr1", 38_000, 45_000, at=38_000, name="in_front_of_the_gene")])
    sample = found["S1"]
    # The two of GENE_A have the first place as a pair, and the first of them also has the third one alone. GENE_C has no symptom of the patient, so Exomiser leaves it out.
    assert sample.places == {"first": {"GENE_A": 1}, "second": {"GENE_A": 1}, "of_a_man": {"GENE_X": 3}, "depth_DEL_chr1_41000_42000": {"GENE_B": 4}, "two_genes": {"GENE_B": 4}}
    assert [*found["S2"].places] == ["in_front_of_the_gene"] and [*found["S2"].places["in_front_of_the_gene"]] == ["GENE_B"]
    assert sample.left_out == {SMALL_CONTIG: ["unplaced"], BREAKEND: ["one_end"]}
    assert (sample.summary["records"], sample.summary["given"], sample.summary["annotated"], sample.summary["nothing"]) == (10, 8, 5, 3)
    assert (sample.summary["version"], sample.summary["reads_genotypes"]) == ("15.1.0", True)
    text = sample.lines["first"]["statements"][0]["text"]
    assert "place 1" in text and "autosomal recessive" in text and "UNCERTAIN_SIGNIFICANCE" in text
    assert "X-linked recessive" in sample.lines["of_a_man"]["statements"][0]["text"]
    assert {*judge.networks.read_text().split()} == {"lo"}


def test_a_referral_without_terms_gets_a_reason_for_every_variant(judge):
    _, found = judge(S1=[record("chr1", 11_000), record("chr1", 12_000), deletion("chr1", 41_000, 42_000)], terms=[])
    left_out = {(entry["class"], entry["records"]): entry["reason"] for entry in found["S1"].summary["left_out"]}
    assert found["S1"].lines == {} and left_out == dict.fromkeys((("small", 2), ("structural", 1)), "The referral has no HPO term, and Exomiser orders the genes by the symptoms.")


def test_archives_that_cannot_be_used_stop_the_task_and_the_job_log_names_nothing(judge):
    records, whole = [record("chr1", 11_000, name="secret")], exomiser_files.genome()
    others = {"cut.zip": whole[: len(whole) // 2], "no_variants.zip": exomiser_files.genome(without=["variants.mv.db"]), "broken.zip": exomiser_files.genome(transcripts="no JSON")}
    run, _ = judge(wait=False, terms=[HEART], others=others, Cut=(records, ("cut.zip", "phenotype.zip")), Lacks=(records, ("no_variants.zip", "phenotype.zip")), Broken=(records, ("broken.zip", "phenotype.zip")),
                   Swapped=(records, ("phenotype.zip", "genome.zip")))
    for name in ("Cut", "Lacks", "Broken", "Swapped"):
        with pytest.raises(AssertionError):
            run.wait(f"exomiser__{name}")
    logs = run.failure_logs()
    for reason in ("genome.zip is no complete zip archive", "genome.zip has no 2512_hg38_variants.mv.db", "Exomiser failed", "genome.zip has no directory with the data of a release"):
        assert reason in logs, logs
    assert "secret" not in logs and HEART not in logs and not [*run.results.glob("*/exomiser.json")]


def test_the_symptoms_stay_out_of_sight_and_the_unpacked_data_go_away(judge):
    run, _ = judge(S1=[record("chr1", 11_000, name="secret")])
    assert files.open_to_others(run, "secret") == [] and files.open_to_others(run, SEIZURE) == []
    assert not [*(run.path / "work").rglob("*.mv.db")]


def test_the_real_exomiser_accepts_the_command_up_to_its_data(judge, runtime_image):
    """The data here are invented, so it has to fail. The file about which it complains shows that it understood where they are, and which release."""
    run, _ = judge(wait=False, real_image=runtime_image("gwflow-ont-exomiser"), S1=[record("chr1", 11_000)])
    with pytest.raises(AssertionError):
        run.wait()
    assert "Exomiser failed" in run.failure_logs()
    log, = (run.path / "work").rglob("exomiser.log")
    assert "data/2512_hg38/2512_hg38_transcripts_ensembl.ser does not look like a Jannovar database" in log.read_text()


def test_the_real_exomiser_has_every_setting_in_its_own_analysis_of_a_genome(judge, runtime_image):
    run, _ = judge(S1=[record("chr1", 11_000)])
    path, = (run.path / "work").rglob("analysis.yml")
    analysis = json.loads(path.read_text())["analysis"]
    examples = {name: subprocess.run([shutil.which("apptainer"), "exec", runtime_image("gwflow-ont-exomiser"), "cat", f"/opt/exomiser/examples/{name}"], check=True, capture_output=True, text=True).stdout
                for name in ("test-analysis-genome.yml", "preset-genome-analysis.yml")}
    assert all(f"  {name}:" in examples["test-analysis-genome.yml"] for name in analysis)
    preset = "".join(line for line in examples["preset-genome-analysis.yml"].splitlines(keepends=True) if not line.lstrip().startswith("#"))
    steps = [name for step in analysis["steps"] for name in step]
    order = [preset.index(f"{name}:") for name in steps]
    assert order == sorted(order)
    # The shares of this test are those of the preset, which writes them in percent.
    numbers = {name: float(value) for name, value in re.findall(r"(\w+): ([0-9.]+)", preset)}
    given = {name: value for step in analysis["steps"] for options in step.values() for name, value in options.items() if name in ("minPriorityScore", "maxFrequency")}
    assert analysis["inheritanceModes"] | given == numbers
    assert all(f"{name}," in preset or f"{name}\n" in preset for name in analysis["frequencySources"]) and "MVP" in preset
