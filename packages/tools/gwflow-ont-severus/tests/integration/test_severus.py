"""What a reader learns about rearrangements, with the real Severus on invented reads."""

import gzip
import json
import re
from pathlib import Path

import pytest
from gwflow_ont_module_result import MODULE_RESULT_SCHEMA, broken_rules
from gwflow_ont_samples import schema_problems
from synthetic_rearrangements import COMPLEX, GENOME, INVERSION, TRANSLOCATION, person, write_files
from synthetic_svs import damaged

CONTIGS = {name: len(sequence) for name, sequence in GENOME.items()} | {"chrY": 50000}
PARAMETERS = {"min_share": 0.05, "min_mapping_quality": 10, "min_sv_length": 50, "max_junction_distance": 50, "max_distance": 500}


def callset(*records, sample="S1"):
    """The merged callset. A record is its place, type, end or ALT, filter, and callers."""
    lines = ["##fileformat=VCFv4.2", f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}", "chr1\t5000\t.\tA\tG\t50\tPASS\tCALLERS=deepvariant,longcalld\tGT\t0/1"]
    for contig, position, kind, end, tier, callers in records:
        alt, end = (end, "") if kind == "BND" else (f"<{kind}>", f"END={end};")
        lines.append(f"{contig}\t{position}\tsv{len(lines)}\tN\t{alt}\t.\t{tier}\tSVTYPE={kind};{end}CALLERS={callers}\tGT\t0/1")
    return gzip.compress("".join(f"{line}\n" for line in lines).encode())


@pytest.fixture
def judge(run_directory, runtime_image, tmp_path):
    """Run the Task on one person. Return the run directory, the loci of the document by name, and its measurements."""
    def judge(copies, records=(), depth=10, change=None, wait=True, calls=None):
        written = write_files(runtime_image("gwflow-ont-minimap2"), tmp_path / "S1", copies, depth)
        files = {f"S1/{name}": path for name, path in written.items()} | {"S1/calls.vcf.gz": calls or callset(*records), "S1/calls.vcf.gz.tbi": b"unused"}
        if change:
            files |= change(written)
        files |= {"repeats.bed": "chr1\t70000\t70100\n", "samples.json": {"samples": ["S1"], "contigs": CONTIGS, "parameters": PARAMETERS}}
        run = run_directory(Path(__file__).with_name("samples.py"), files=files, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-severus")}, cores=2)
        run.run()
        if not wait:
            return run, None, None
        run.wait()
        document = json.loads((run.results / "S1/result.json").read_text())
        assert schema_problems(document, MODULE_RESULT_SCHEMA) + broken_rules(document) == []
        return run, {locus["name"]: locus for locus in document["loci"]}, {row["metric"]: row["value"] for row in document["measurements"]}
    return judge


def test_each_rearrangement_is_told_together_with_what_the_merged_callset_says(judge):
    _, loci, measured = judge(person(INVERSION, TRANSLOCATION, COMPLEX), records=[
        ("chr4", 30001, "INV", 60000, "check", "sniffles2,cutesv"),
        ("chr1", 40000, "BND", "N[chr2:30001[", "check", "sniffles2"),
        ("chr3", 110000, "DEL", 130000, "check", "cnvpytor"),
        ("chr2", 60000, "BND", "N]chrX:30000]", "check", "svpg"),
        ("chr4", 70000, "INV", 75000, "check", "cutesv"),
        ("chr1", 0, "BND", ".[chr4:80000[", "check", "sniffles2"),
    ])
    inversion, only_there = loci["inversions"]["findings"]
    assert inversion["kind"] == "inversion" and inversion["details"]["tier"] == "check"
    place, = inversion["regions"]
    assert place["chromosome"] == "chr4" and abs(place["start"] - 30000) < 10 and abs(place["end"] - 60000) < 10
    junction, = inversion["details"]["junctions"]
    assert junction["reads_with"] >= 5 and junction["reads_without"] >= 5
    assert [record["callers"] for record in junction["in_callset"]] == [["sniffles2", "cutesv"]]
    assert "The merged callset has it too" in inversion["summary"] and "sniffles2" in inversion["summary"]

    # The callset calls it sv3, so the integration does not add it again.
    variant, = inversion["variants"]
    assert (variant["type"], variant["chromosome"], variant["records"]) == ("INV", "chr4", ["sv3"]) and abs(variant["position"] - 30000) < 10 and abs(variant["end"] - 60000) < 10

    # A caller of the whole genome has an inversion that Severus does not see.
    assert [variant["records"] for variant in only_there["variants"]] == [["sv7"]]
    assert only_there["details"]["seen_by"] == ["cutesv"] and "Severus does not report it" in only_there["summary"]

    # The callset has one record for the two junctions, which are at the same place.
    translocation, other, at_the_end = loci["translocations"]["findings"]
    assert {region["chromosome"] for region in translocation["regions"]} == {"chr1", "chr2"} and len(translocation["details"]["junctions"]) == 2
    assert "The merged callset has it too: BND at chr1:40,000, check, from sniffles2." in translocation["summary"]
    assert {region["chromosome"] for region in other["regions"]} == {"chr2", "chrX"} and other["details"]["seen_by"] == ["svpg"]
    assert [variant["records"] for variant in translocation["variants"]] == [["sv4"], ["sv4"]] and [variant["records"] for variant in other["variants"]] == [["sv6"]]
    assert all(variant["type"] == "BND" and variant["end"] is None for variant in translocation["variants"])
    # The alleles name the other side.
    assert all({variant["chromosome"], re.search("[a-zA-Z0-9]+(?=:)", variant["alternative"])[0]} == {"chr1", "chr2"} for variant in translocation["variants"])
    # VCF writes the position 0 for a breakend at the very end of a chromosome.
    assert at_the_end["regions"] == [{"chromosome": "chr1", "start": 0, "end": 1}, {"chromosome": "chr4", "start": 79999, "end": 80000}]

    event, = loci["complex"]["findings"]
    assert event["kind"] == "complex_rearrangement" and len(event["details"]["junctions"]) == 4
    assert "The merged callset has only a part of it: DEL at chr3:110,000, check, from cnvpytor." in event["summary"]
    assert sorted((variant["records"], variant["type"]) for variant in event["variants"])[-1][0] == ["sv5"] and [variant["records"] for variant in event["variants"]].count([]) == 3
    # The ten deletions belong to the merged callset, and are no rearrangements.
    assert measured["left_to_the_callset"] == 10 and 15 < measured["median_depth"] < 25


def test_a_person_without_rearrangements(judge):
    run, loci, _ = judge(person())
    assert {locus["state"] for locus in loci.values()} == {"no_finding"}
    assert json.loads((run.results / "S1/versions.json").read_text()) == {"severus": "1.7"}


def without(*chromosomes):
    return person(INVERSION, chromosomes=[name for name in GENOME if name not in chromosomes])


@pytest.mark.parametrize("copies, depth, reason", [
    ([], 10, "The alignment has no reads"),
    (without("chrX"), 10, "The alignment has no reads on chrX"),
    (person(INVERSION), 1, "Severus needs 3"),
], ids=["no reads", "a chromosome without reads", "two reads at each place"])
def test_nothing_is_said_about_a_sample_that_severus_cannot_judge(judge, copies, depth, reason):
    run, loci, _ = judge(copies, records=[("chr4", 30001, "INV", 60000, "check", "cutesv")], depth=depth)
    assert {(locus["state"], locus["not_assessed"]["cause"]) for locus in loci.values()} == {("not_assessed", "gate_failed")}
    assert all(reason in locus["not_assessed"]["reason"] for locus in loci.values()), loci
    assert (run.results / "S1/severus.vcf").exists()


def open_to_others(run):
    """The files of a run directory that other users of the computer can read."""
    return [path for name in (".gwf", "work", "results") for path in (run.path / name).rglob("*")
            if path.is_file() and not path.is_symlink() and path.stat().st_mode & 0o004]


def job_logs(run):
    return [path.read_text(errors="replace") for path in open_to_others(run) if path.is_relative_to(run.path / ".gwf/logs")]


def test_nothing_about_the_sample_is_in_a_file_that_everybody_can_read(judge):
    run, _, _ = judge(person(INVERSION))
    assert all(path.stat().st_mode & 0o007 == 0 for path in (run.results / "S1").iterdir())
    assert job_logs(run) and not any("chr4" in text or "nversion" in text for text in job_logs(run)), job_logs(run)
    names = {path.name for path in open_to_others(run)}
    assert not names & {"result.json", "severus.vcf", "clusters.tsv", "severus.log"} and not any(name.endswith((".html", ".txt")) for name in names), names


@pytest.mark.parametrize("broken", [
    {"change": lambda files: {"S1/alignment.bam": damaged(files["alignment.bam"])}},
    {"calls": callset()[:-20]},
    {"calls": callset(sample="S2")},
], ids=["damaged alignment", "incomplete callset", "callset of another sample"])
def test_a_file_that_cannot_be_read_stops_the_job(judge, broken):
    run, _, _ = judge(person(INVERSION), wait=False, **broken)
    assert run.gwflow("wait", check=False).returncode and not (run.results / "S1/result.json").exists()
    assert any("they are in severus.log" in text for text in job_logs(run))
