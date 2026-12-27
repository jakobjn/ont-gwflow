"""The real AnnotSV, with a small directory of invented annotations."""

import json
from pathlib import Path

import integrated_files as files
import pytest
from annotsv_files import archive
from containers import without_network
from gwflow_ont_annotation_result import ANNOTATION_SCHEMA, LINE_SCHEMA
from gwflow_ont_samples import schema_problems
from integrated_files import CONTIGS, deletion, depth_deletion, record, second_copy


@pytest.fixture
def judge(run_directory, runtime_image, tmp_path):
    def judge(archives={"annotations.tar.gz": archive()}, wait=True, **samples):
        """The run, and what the result says about each sample. A sample is its records, or a pair of them and the name of its archive."""
        path, judge.networks = without_network(tmp_path)
        chosen = {sample: content if isinstance(content, tuple) else (content, "annotations.tar.gz") for sample, content in samples.items()}
        given = {"unused": "unused", "samples.json": {sample: name for sample, (_, name) in chosen.items()}} | archives
        given |= {f"{sample}/integrated.vcf.gz": files.callset(records, contigs=CONTIGS | {"chrUn_1": 200_000}) for sample, (records, _) in chosen.items()}
        run = run_directory(Path(__file__).with_name("samples.py"), files=given, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-annotsv"), "PATH": path}, cores=2, memory="4g")
        run.run()
        if not wait:
            return run, None
        run.wait()
        found = {}
        for sample in chosen:
            summary, lines = json.loads((run.results / sample / "annotsv.json").read_text()), {line["id"]: line for line in files.json_lines(run.results / sample / "annotsv.jsonl.gz")}
            assert schema_problems(summary, ANNOTATION_SCHEMA) == [] and [problem for line in lines.values() for problem in schema_problems(line, LINE_SCHEMA)] == []
            found[sample] = summary, lines
        return run, found
    return judge


def test_each_deletion_and_duplication_gets_a_class_and_every_other_record_a_reason(judge):
    seq = "ACGTTGCAAC" * 7
    records = [
        deletion("chr1", 10_500, 19_500, name="whole_region"), deletion("chr1", 10_500, 19_500, name="same_place"), deletion("chr1", 39_000, 51_000, name="frequent", tier="check"),
        depth_deletion("chr1", 60_000, 70_000), record("chr1", 10_600, SVTYPE="DUP", END=19_600, SVLEN=9000, name="more"), second_copy("chr1", 10_600, 19_600, at=9000, name="as_insertion"), record("chr1", 80_000, f"A{seq}>A", SVTYPE="DEL", END=80_070, SVLEN=-70, name="sequence"),
        deletion("chrX", 19_000, 31_000, name="of_a_man", genotype="1/1", zygosity="hemizygous", copies="1"), record("chr1", 900, name="snv"), record("chr1", 950, name="snv_2"),
        record("chr1", 11_000, f"A>A{seq}", SVTYPE="INS", END=11_000, SVLEN=70, name="insertion"), record("chr1", 12_000, SVTYPE="INV", END=13_000, SVLEN=1000, name="inversion"),
        record("chr1", 65_000, "N>N[chr2:900[", SVTYPE="BND", name="breakend"), deletion("chrM", 100, 1000, name="mito"), deletion("chrUn_1", 100, 1000, name="unplaced")]
    _, found = judge(S1=records)
    summary, lines = found["S1"]
    classes = {name: [(statement["name"], statement["gene_name"], statement["value"]) for statement in line["statements"]] for name, line in lines.items()}
    assert classes == {"whole_region": [("acmg_class", None, 5)], "same_place": [("acmg_class", None, 5)], "frequent": [("acmg_class", None, 1)], "depth_DEL_chr1_60000_70000": [("acmg_class", None, 3)],
                       **dict.fromkeys(("more", "as_insertion"), [("acmg_class", None, 5)]), "sequence": [("acmg_class", None, 3)], "of_a_man": [("acmg_class", None, 3)]}
    text = lines["whole_region"]["statements"][0]["text"]
    assert "class 5" in text and "score 1" in text and "P_loss_source" in text
    assert "P_gain_source" in lines["more"]["statements"][0]["text"] and lines["as_insertion"]["statements"] == lines["more"]["statements"]
    left_out = {(entry["state"], entry["reason"]): entry["ids"] or entry["records"] for entry in summary["left_out"]}
    assert left_out == {("not_given", "AnnotSV judges only structural variants."): 2, ("not_given", "AnnotSV ranks only deletions and duplications."): ["insertion", "inversion", "breakend"],
                        ("not_given", "The rules that AnnotSV follows are for chr1 to chr22, chrX, and chrY."): ["mito", "unplaced"]}
    assert (summary["records"], summary["given"], summary["annotated"], summary["nothing"]) == (15, 8, 8, 0)
    assert (summary["version"], summary["databases"], summary["reads_genotypes"]) == ("3.5.11", ["annotsv_annotations"], False)
    assert judge.networks.read_text().split() == ["lo"]


def test_a_sample_without_deletions_and_duplications(judge):
    _, found = judge(S1=[record("chr1", 900)])
    summary, lines = found["S1"]
    assert (summary["records"], summary["given"], lines) == (1, 0, {})


def test_annotations_that_cannot_be_used_stop_the_task_and_the_job_log_names_no_variant(judge):
    whole, records = archive(), [deletion("chr1", 10_500, 19_500, name="secret")]
    archives = {"no_omim.tar.gz": archive(without=["Gene-based/OMIM/20261201_morbid.tsv"]), "cut.tar.gz": whole[: len(whole) // 2], "no_genes.tar.gz": archive(without=["Genes/GRCh38/genes.RefSeq.sorted.bed"])}
    run, _ = judge(archives, wait=False, Omim=(records, "no_omim.tar.gz"), Cut=(records, "cut.tar.gz"), Genes=(records, "no_genes.tar.gz"))
    for name in ("Omim", "Cut", "Genes"):
        with pytest.raises(AssertionError):
            run.wait(f"annotsv__{name}")
    logs = run.failure_logs()
    for reason in ("AnnotSV gave no class to any variant. A part of its annotations is missing.", "The archive with the annotations cannot be unpacked", "AnnotSV failed"):
        assert reason in logs, logs
    assert "secret" not in logs and not [*run.results.glob("*/annotsv.json")]


def test_the_unpacked_annotations_go_away_and_other_users_cannot_read_which_variants_there_are(judge):
    run, _ = judge(S1=[deletion("chr1", 10_500, 19_500, name="secret")])
    assert files.open_to_others(run, "secret") == [] and not [*(run.path / "work").rglob("Annotations_Human")]
