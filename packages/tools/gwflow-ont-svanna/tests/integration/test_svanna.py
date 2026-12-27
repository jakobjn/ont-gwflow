"""The real SvAnna, with a small invented database."""

import gzip
import json
from pathlib import Path

import integrated_files as files
import pytest
import svanna_files
from containers import without_network
from gwflow_ont_annotation_result import ANNOTATION_SCHEMA, LINE_SCHEMA
from gwflow_ont_samples import schema_problems
from integrated_files import CONTIGS, deletion, depth_deletion, record, second_copy
from svanna_files import HEART, OLD_SEIZURE, SEIZURE

ONTOLOGY = {"terms": "hp.json", "diseases": "phenotype.hpoa", "disease_genes": "mim2gene_medgen", "gene_names": "hgnc.txt"}
OTHER_TABLE = "# Information content of the most informative common ancestor for term pairs\n# HPO=2025-01-01;HPOA=2025-01-01;CREATED=2025-01-02\nterm_a,term_b,ic_mica\n"
SMALL = "not_given", "SvAnna gets only structural variants."


class Sample:
    def __init__(self, directory):
        self.summary = json.loads((directory / "svanna.json").read_text())
        self.lines = {line["id"]: line for line in files.json_lines(directory / "svanna.jsonl.gz")}
        assert schema_problems(self.summary, ANNOTATION_SCHEMA) == [] and [problem for line in self.lines.values() for problem in schema_problems(line, LINE_SCHEMA)] == []
        self.left_out = {(entry["state"], entry["reason"]): entry["ids"] or entry["records"] for entry in self.summary["left_out"]}
        self.statements = {}
        for name, line in self.lines.items():
            self.statements[name], = line["statements"]
        self.places = {name: statement["value"] for name, statement in self.statements.items()}


@pytest.fixture
def judge(run_directory, runtime_image, tmp_path):
    def judge(wait=True, terms=(SEIZURE,), others={}, **samples):
        """The run, and what the result says about each sample. A sample is its records, or a pair of them and the name of its database."""
        path, judge.networks = without_network(tmp_path)
        image = runtime_image("gwflow-ont-svanna")
        published = svanna_files.files(image)
        chosen = {sample: content if isinstance(content, tuple) else (content, "svanna.zip") for sample, content in samples.items()}
        given = {"unused": "unused", "samples.json": {sample: name for sample, (_, name) in chosen.items()}, "svanna.zip": published["database"]}
        given |= {name: published[field] for field, name in ONTOLOGY.items()} | others
        for sample, (records, _) in chosen.items():
            given |= {f"{sample}/integrated.vcf.gz": files.callset(records, contigs=CONTIGS | {"chrEBV": 171_823}), f"{sample}/referral.json": {"hpo_terms": [*terms], "gene_panel": None}}
        run = run_directory(Path(__file__).with_name("samples.py"), files=given, env={"WORKFLOW_SIF": image, "PATH": path}, cores=2, memory="2g")
        run.run()
        if not wait:
            return run, None
        run.wait()
        return run, {sample: Sample(run.results / sample) for sample in chosen}
    return judge


def test_every_structural_variant_has_a_place_or_a_reason(judge):
    seq = "ACGTTGCAAC" * 7
    records = [
        deletion("chr1", 10_500, 19_500, name="seizures"), deletion("chr1", 10_500, 19_500, name="same_place", tier="check"), depth_deletion("chr1", 9_000, 21_000),
        record("chr1", 11_950, f"A{seq}>A", SVTYPE="DEL", END=12_020, SVLEN=-70, name="end_of_exon"), deletion("chr1", 60_000, 61_000, name="between_genes"),
        record("chr1", 11_000, f"A>A{seq}", SVTYPE="INS", END=11_000, SVLEN=70, name="insertion"), record("chr1", 11_100, SVTYPE="INS", END=11_100, name="no_length"),
        record("chr1", 15_000, "N>N[chr2:900[", SVTYPE="BND", name="other_contig"), record("chr1", 15_100, "N>N[chr1:90000[", SVTYPE="BND", name="same_contig"),
        record("chr1", 15_200, "N>N.", SVTYPE="BND", name="single_end"), record("chr1", 10_600, SVTYPE="DUP", END=19_600, SVLEN=9000, name="more"), second_copy("chr1", 10_600, 19_600, at=9000, name="as_insertion"),
        record("chr1", 9_900, SVTYPE="INV", END=15_000, SVLEN=5100, name="inversion"), deletion("chrEBV", 100, 1000, name="virus"), record("chr1", 900, name="snv"), record("chr1", 950, name="snv_2")]
    _, found = judge(S1=records)
    sample = found["S1"]
    assert {*sample.places} == {"seizures", "same_place", "depth_DEL_chr1_9000_21000", "end_of_exon", "insertion", "other_contig", "single_end", "more", "as_insertion", "inversion"}
    # The same change has the same place, whatever its tier.
    assert sample.places["seizures"] == sample.places["same_place"] == 1 and sample.places["as_insertion"] == sample.places["more"]
    assert sample.left_out == {
        SMALL: 2, ("not_given", "SvAnna gives no score to a breakend whose other end is on the same contig."): ["same_contig"],
        ("not_given", "SvAnna needs the length of an insertion, and nobody knows it."): ["no_length"], ("no_answer", "SvAnna left it out of its result, and gives the reason only in its messages."): ["virus"]}
    assert (sample.summary["records"], sample.summary["given"], sample.summary["annotated"], sample.summary["nothing"]) == (16, 12, 10, 1)
    assert (sample.summary["version"], sample.summary["reads_genotypes"]) == ("1.2.1", False)
    assert {*judge.networks.read_text().split()} == {"lo"}


def test_a_frequent_variant_comes_after_every_other_one(judge):
    records = [deletion("chr1", 38_000, 80_000, name="rare"), deletion("chr1", 39_000, 51_000, name="frequent"), record("chr1", 41_000, SVTYPE="INS", END=41_000, SVLEN=300, name="small_effect")]
    _, found = judge(S1=records, terms=[HEART])
    sample = found["S1"]
    assert sample.places == {"rare": 1, "small_effect": 2, "frequent": 3}
    scores = {name: float(statement["text"].partition("the score ")[2].split()[0].rstrip(".,")) for name, statement in sample.statements.items()}
    assert scores["frequent"] > scores["small_effect"]
    assert "place 3 of 3" in sample.statements["frequent"]["text"] and "more than 1%" in sample.statements["frequent"]["text"] and "%" not in sample.statements["rare"]["text"]


def test_a_gene_without_a_link_to_the_symptoms_has_a_place_too_and_the_result_says_so(judge):
    _, found = judge(S1=[deletion("chr1", 10_500, 19_500, name="only_seizures"), deletion("chr1", 38_000, 80_000, name="heart")], terms=[HEART])
    assert found["S1"].places == {"heart": 1, "only_seizures": 2}
    assert any("without any link to the symptoms" in limitation for limitation in found["S1"].summary["limitations"])


def test_terms_that_svanna_does_not_know_and_a_referral_without_terms(judge):
    records = [deletion("chr1", 10_500, 19_500, name="seizures"), record("chr1", 900, name="snv")]
    # The first is an earlier name of Seizure, the second is obsolete, and the third does not exist.
    run, found = judge(S1=records, terms=[OLD_SEIZURE, "HP:0009998", "HP:9999999"])
    assert found["S1"].places == {"seizures": 1}
    assert any("2 of the 3 HPO terms" in limitation for limitation in found["S1"].summary["limitations"]), found["S1"].summary["limitations"]
    (run.path / "S1/referral.json").write_text(json.dumps({"hpo_terms": [], "gene_panel": None}))
    run.run()
    run.wait()
    sample = Sample(run.results / "S1")
    assert (sample.summary["given"], sample.lines) == (0, {})
    assert sample.left_out == {SMALL: 1, ("not_given", "The referral has no HPO term that SvAnna knows, and without one SvAnna gives every variant the score 0."): 1}


def test_a_sample_without_structural_variants(judge):
    _, found = judge(S1=[record("chr1", 900)])
    assert (found["S1"].summary["records"], found["S1"].summary["given"], found["S1"].lines, found["S1"].left_out) == (1, 0, {}, {SMALL: 1})


def test_a_database_that_cannot_be_used_stops_the_task_and_the_job_log_names_nothing(judge, runtime_image):
    published, records = svanna_files.files(runtime_image("gwflow-ont-svanna"))["database"], [deletion("chr1", 10_500, 19_500, name="secret")]
    archives = {"cut.zip": published[: len(published) // 2], "other.zip": svanna_files.archive({"readme.txt": b"nothing"}),
                "broken.zip": svanna_files.archive({"svanna_db.mv.db": b"x", "gencode.v38.genes.json.gz": b"x"})}
    run, _ = judge(wait=False, others=archives, Cut=(records, "cut.zip"), Other=(records, "other.zip"), Broken=(records, "broken.zip"))
    for name in ("Cut", "Other", "Broken"):
        with pytest.raises(AssertionError):
            run.wait(f"svanna__{name}")
    logs = run.failure_logs()
    for reason in ("The database of SvAnna is no complete zip archive", "The database of SvAnna has no svanna_db.mv.db", "SvAnna failed"):
        assert reason in logs, logs
    assert "secret" not in logs and SEIZURE not in logs and not [*run.results.glob("*/svanna.json")]


def test_a_table_of_another_release_of_hpo_is_refused(judge):
    run, _ = judge(wait=False, others={"other_table.csv.gz": gzip.compress(OTHER_TABLE.encode())}, S1=[deletion("chr1", 10_500, 19_500)])
    with pytest.raises(AssertionError):
        run.wait("svanna__S1")
    assert "The similarity table belongs to another release of phenotype.hpoa" in run.failure_logs()


def test_the_table_has_the_pairs_of_related_terms(judge):
    run, _ = judge(S1=[record("chr1", 900)])
    lines = gzip.decompress((run.results / "similarity/term-pair-similarity.csv.gz").read_bytes()).decode().splitlines()
    pairs = {frozenset(line.split(",")[:2]) for line in lines if line.startswith("HP:")}
    # A seizure is a change of the nervous system, and shares nothing with one of the heart.
    assert {SEIZURE, "HP:0000707"} in pairs and {SEIZURE, HEART} not in pairs
    assert json.loads((run.results / "similarity/versions.json").read_text()) == {"svanna": "1.2.1"}


def test_the_symptoms_stay_out_of_sight_and_the_unpacked_database_goes_away(judge):
    run, _ = judge(S1=[deletion("chr1", 10_500, 19_500, name="secret")])
    assert files.open_to_others(run, "secret") == [] and files.open_to_others(run, '"HP:') == []
    assert not [*(run.path / "work").rglob("*.mv.db")]
