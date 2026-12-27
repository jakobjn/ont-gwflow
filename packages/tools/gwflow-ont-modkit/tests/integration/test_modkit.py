"""What a reader learns about the methylation of a region, with the real modkit on invented reads."""

import csv
import json
import re
from pathlib import Path

import pytest
from gwflow_ont_module_result import MODULE_RESULT_SCHEMA, broken_rules
from gwflow_ont_samples import KARYOTYPE_SCHEMA, schema_problems
from karyotype_documents import karyotype
from synthetic_methylation import BOUNDARY, write_files
from synthetic_svs import damaged

PARAMETERS = {"min_studies": 3, "min_mapping_quality": 10, "unsure_calls": 0.1}
KARYOTYPE = karyotype("XY", chr21=3)


@pytest.fixture
def measure(run_directory, runtime_image, tmp_path):
    """Run the Task on one person. Return the run directory, and the loci of the document by chromosome."""
    def measure(document=KARYOTYPE, damage=False, wait=True, **options):
        assert schema_problems(document, KARYOTYPE_SCHEMA) == []
        written = write_files(runtime_image("gwflow-ont-longphase"), tmp_path, **options)
        files = {f"S1/{name}": path for name, path in written.items()} | {"S1/karyotype.json": document}
        if damage:
            files["S1/alignment.bam"] = damaged(written["alignment.bam"])
        files["samples.json"] = {"samples": ["S1"], "parameters": PARAMETERS}
        run = run_directory(Path(__file__).with_name("samples.py"), files=files, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-modkit")}, cores=2)
        run.run()
        if not wait:
            return run, None
        run.wait()
        document = json.loads((run.results / "S1/result.json").read_text())
        assert schema_problems(document, MODULE_RESULT_SCHEMA) + broken_rules(document) == []
        return run, {locus["regions"][0]["chromosome"]: locus for locus in document["loci"]}
    return measure


def test_each_haplotype_of_each_phase_set_has_its_own_methylation(measure):
    run, loci = measure()
    finding, = loci["chr11"]["findings"]
    first, second = finding["details"]["haplotypes"]
    assert (first["phase_set"], first["haplotype"], second["phase_set"], second["haplotype"]) == (100, 1, 100, 2)
    assert first["share_5mc"] > 0.98 and second["share_5mc"] < 0.02 and first["reads"] > 5 and second["reads"] > 5 and second["calls"] > 100
    assert f"haplotype 1 has 5mC at {first['share_5mc']:.0%} of {first['calls']} calls on {first['reads']} reads" in finding["summary"]
    assert "abnormal" not in finding["summary"] and "PatMat v0.0.0" in loci["chr11"]["title"] and "mother" in loci["chr11"]["title"]

    # The names of the haplotypes change where two phase sets meet. Put together by the name alone, both would look half methylated.
    finding, = loci["chr15"]["findings"]
    shares = {(row["phase_set"], row["haplotype"]): row["share_5mc"] for row in finding["details"]["haplotypes"]}
    assert {key for key, share in shares.items() if share > 0.98} == {(100, 1), (BOUNDARY, 2)}
    assert {key for key, share in shares.items() if share < 0.02} == {(100, 2), (BOUNDARY, 1)}
    assert "Haplotype 1 of one phase set can be haplotype 2 of another" in finding["summary"]

    # The only chrX of a man has no haplotypes, and this is no failure.
    finding, = loci["chrX"]["findings"]
    only, = finding["details"]["haplotypes"]
    assert (only["phase_set"], only["haplotype"]) == (None, None) and only["share_5mc"] < 0.02 and "the only copy has 5mC" in finding["summary"]

    reasons = {name: loci[name]["not_assessed"] for name in ("chr20", "chr21", "chr4")}
    assert {reason["cause"] for reason in reasons.values()} == {"gate_failed"}
    # What the reads say together helps a person who looks for a lost region or for two copies from the same parent.
    assert "No phase set has reads of both haplotypes" in reasons["chr20"]["reason"]
    assert re.search("All reads together have 5mC at [45][0-9]%", reasons["chr20"]["reason"]), reasons["chr20"]
    assert "3 copies of chr21" in reasons["chr21"]["reason"] and "No read" in reasons["chr4"]["reason"]

    assert not any(locus["genes"] == ["OTHER"] for locus in loci.values()), "Two studies are too few"
    with (run.results / "S1/methylation.tsv").open() as file:
        rows = [*csv.DictReader(file, delimiter="\t")]
    assert {row["locus"].split("_")[1] for row in rows} == {"chr11", "chr15", "chr20", "chr21", "chrX"}
    assert json.loads((run.results / "S1/versions.json").read_text()) == {"modkit": "0.6.4"}


@pytest.mark.parametrize("copies, unclear", [({"chr15": 2.4}, "chr15"), ({"sexes": "not_confident"}, "chrX")], ids=["an autosome", "the sex chromosomes"])
def test_an_unclear_number_of_copies_is_not_judged(measure, copies, unclear):
    """2.4 copies are nearer to two than to three, but a chromosome like that can have a third copy in a part of the cells."""
    _, loci = measure(karyotype(**{"sexes": "XY"} | copies), chromosomes=("chr11", "chr15", "chrX"))
    assert {name: locus["state"] for name, locus in loci.items()} == {"chr11": "finding", "chr15": "finding", "chrX": "finding", unclear: "not_assessed"}
    assert f"The number of copies of {unclear} is not clear" in loci[unclear]["not_assessed"]["reason"]


def without_methylation(records):
    return [[field for field in record if not str(field).startswith(("MM:", "ML:", "MN:"))] for record in records]


@pytest.mark.parametrize("change, reason", [
    (without_methylation, "no read of these regions has methylation"),
    (lambda records: [], "No read"),
], ids=["reads without methylation", "no reads"])
def test_reads_that_modkit_cannot_use(measure, change, reason):
    """modkit stops with an error on both."""
    _, loci = measure(chromosomes=("chr11", "chrX"), change=change)
    assert all(locus["not_assessed"]["cause"] == "gate_failed" and reason.lower() in locus["not_assessed"]["reason"].lower() for locus in loci.values()), loci


def open_to_others(run):
    """The files of a run directory that other users of the computer can read."""
    return [path for name in (".gwf", "work", "results") for path in (run.path / name).rglob("*")
            if path.is_file() and not path.is_symlink() and path.stat().st_mode & 0o004]


def job_logs(run):
    return [path.read_text(errors="replace") for path in open_to_others(run) if path.is_relative_to(run.path / ".gwf/logs")]


def test_nothing_about_the_sample_is_in_a_file_that_everybody_can_read(measure):
    run, _ = measure(chromosomes=("chr11",))
    assert all(path.stat().st_mode & 0o007 == 0 for path in (run.results / "S1").iterdir())
    assert job_logs(run) and not any("GENE11" in text or "5mC" in text for text in job_logs(run)), job_logs(run)
    names = {path.name for path in open_to_others(run)}
    assert not names & {"result.json", "methylation.tsv", "calls.tsv", "regions.bam", "modkit.log"}, names


def test_a_damaged_alignment_stops_the_job(measure):
    """modkit 0.6.4 waits forever for such a file."""
    run, _ = measure(damage=True, wait=False)
    assert run.gwflow("wait", check=False).returncode and not (run.results / "S1/result.json").exists()
    assert any("they are in modkit.log" in text for text in job_logs(run))
