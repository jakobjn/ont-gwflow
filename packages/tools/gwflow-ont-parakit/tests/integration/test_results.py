"""What the module says about invented reads of an invented graph, with the real tools."""

import json
import os
from pathlib import Path

import pytest
from gwflow_ont_module_result import MODULE_RESULT_SCHEMA, broken_rules
from gwflow_ont_samples import schema_problems
from in_image import in_image
from synthetic_rccx import FIRST_MODULE, NORMAL, SECOND, SECOND_MODULE, graph_files, haplotype, reads

BEFORE, IN, BEHIND = 22_000, 26_500, 29_500  # Places in a module: before the gene, in it, and behind it
# A module that starts as the first one and ends as the second one stands for both.
FUSED = haplotype({0: 1, IN: 2})
WITHOUT_GENE = haplotype({0: 1, BEHIND: 2})


@pytest.fixture
def judge(run_directory, runtime_image, tmp_path):
    """Run the Task for samples of SAM text. Return the run directory and each document."""
    def judge(wait=True, files={}, **samples):
        image = runtime_image("gwflow-ont-parakit")
        for name, text in samples.items():
            (tmp_path / f"{name}.sam").write_text(text)
        in_image(image, tmp_path, "".join(f"samtools view --no-PG -bo {name}.bam {name}.sam\nsamtools index {name}.bam\n" for name in samples))
        staged = {path.name: path for path in tmp_path.iterdir() if path.suffix in (".bam", ".bai")}
        run = run_directory(Path(__file__).with_name("samples.py"), files={"samples.json": [*samples], **staged, **graph_files(), **files}, env={"WORKFLOW_SIF": image})
        run.run()
        if not wait:
            return run
        run.wait()
        found = {name: json.loads((run.results / name / "result.json").read_text()) for name in samples}
        for document in found.values():
            assert schema_problems(document, MODULE_RESULT_SCHEMA) + broken_rules(document) == []
        return run, found
    return judge


def locus(document, name):
    return next(locus for locus in document["loci"] if locus["name"] == name)


def measured(document):
    return {row["metric"]: row["value"] for row in document["measurements"]}


def changes(document):
    return {finding["details"]["change"] for finding in locus(document, "known_variants")["findings"]}


def test_variants_and_fusions_of_the_gene_are_found(judge):
    known = 26_152  # 518T>A, which the pseudogene always has
    run, found = judge(
        normal=reads("normal", [NORMAL, NORMAL]),
        variant=reads("variant", [NORMAL, haplotype(FIRST_MODULE, {0: 2, known: 1, known + 1: 2})]),
        fusion=reads("fusion", [NORMAL, FUSED]))
    normal, variant, fusion = found["normal"], found["variant"], found["fusion"]
    assert [locus["state"] for locus in normal["loci"]] == ["no_finding", "no_finding"], normal
    values = measured(normal)
    assert (values["known_variants_in_the_list"], values["known_variants_that_can_be_found"]) == (3, 2), "One variant of the list is not in the graph"
    assert values["lowest_number_of_reads_at_a_known_variant"] > 10 and values["reads_that_can_show_a_fusion"] > 10, values
    assert values["changes_of_module_that_leave_the_gene_whole"] == 0 and 3 < values["modules_from_reads_over_their_ends"] < 5 and 3 < values["modules_from_the_depth"] < 5, values

    finding, = locus(variant, "known_variants")["findings"]
    assert finding["kind"] == "known_variant" and finding["regions"] == [{"chromosome": "chr6", "start": 32039425, "end": 32039426}]
    details = finding["details"]
    assert details["change"] == "518T>A" and details["classification"].startswith("Conflicting") and details["reads"] > 5 and details["other_reads"] > 5, details
    assert finding["summary"].startswith(f"{details['reads']} reads of CYP21A2 have 518T>A (Ile173Asn), and {details['other_reads']} reads do not.")
    assert locus(variant, "fusions")["state"] == "no_finding"

    finding, = locus(fusion, "fusions")["findings"]
    details = finding["details"]
    assert finding["kind"] == "fusion" and details["starts_as_pseudogene"] and details["reads"] > 3, details
    # The change is between two places where the modules differ.
    assert abs(details["second_module"] - (SECOND + IN)) <= 200 and abs(details["second_module"] - details["first_module"] - 32_800) <= 400, details
    assert changes(fusion) <= {"518T>A"}
    calls = run.results / "fusion/calls.tsv"
    assert "fus_c1_" in calls.read_text()
    readable = [path for path in run.path.rglob("*") if path.is_file() and os.stat(path).st_mode & 0o004]
    logs = [path.read_text(errors="replace") for path in readable if path.is_relative_to(run.path / ".gwf/logs")]
    assert logs and not any("32039" in text or "variants matched" in text for text in logs), logs
    # The work directory of each job has the reads and the messages.
    assert not [path for path in readable if path.name in ("reads.gaf", "reads.gaf.fq", "parakit.log", "calls.tsv", "result.json")]


def test_a_change_of_module_counts_only_if_the_gene_is_not_whole(judge):
    _, found = judge(
        before=reads("before", [NORMAL, haplotype({0: 1, BEFORE: 2})]),
        reverse=reads("reverse", [NORMAL, haplotype(FIRST_MODULE, {0: 2, IN: 1})]))
    assert locus(found["before"], "fusions")["state"] == "no_finding"
    assert measured(found["before"])["changes_of_module_that_leave_the_gene_whole"] == 1
    finding, = locus(found["reverse"], "fusions")["findings"]
    assert not finding["details"]["starts_as_pseudogene"] and "from the module of CYP21A2 to that of CYP21A1P" in finding["summary"]


def test_too_few_reads_do_not_look_like_a_normal_gene(judge):
    """Parakit itself writes the same empty table for all of these."""
    _, found = judge(none=reads("none", []), few=reads("few", [NORMAL, NORMAL], depth=1), short=reads("short", [NORMAL, NORMAL], length=2500), missing=reads("missing", [WITHOUT_GENE, WITHOUT_GENE]))
    for name in ("none", "few", "short"):
        assert locus(found[name], "fusions")["state"] == "not_assessed", (name, found[name])
    for name in ("none", "few"):
        assert locus(found[name], "known_variants")["state"] == "not_assessed", (name, found[name])
        assert measured(found[name])["modules_from_the_depth"] is None
    assert "0 reads reach from before CYP21A2" in locus(found["none"], "fusions")["not_assessed"]["reason"]
    # All reads there are of the pseudogene. So the gene has no variant, but it is not normal.
    assert locus(found["missing"], "fusions")["state"] == "finding"
    assert "or the gene is missing" in locus(found["missing"], "known_variants")["not_assessed"]["reason"]


def test_a_graph_of_another_genome_stops_the_job(judge):
    config = json.loads(graph_files()["config.json"]) | {"c2": "chr6:100-32900"}
    run = judge(wait=False, files={"config.json": config}, S1=reads("S1", []))
    with pytest.raises(AssertionError, match="The analysis of CYP21A2 failed") as error:
        run.wait()
    assert "module of the graph" not in str(error.value), "The messages of the program are in an open log"
    assert not (run.results / "S1").exists()
