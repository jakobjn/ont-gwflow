"""Which calls become one CNV, and what the callset says about the callers behind it."""

import json
from pathlib import Path

import pytest
from gwflow_ont_samples import CNV_CALLSET_SCHEMA, DEPTH_CALLS_SCHEMA, schema_problems
from in_image import in_image

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
OFF = {"spectre": 'Switched off: its license is "unclear".'}


def document(caller, *calls, reason=None):
    """The depth calls document of a caller. A call is (chromosome, start, end, type, copies)."""
    chromosomes = ("chrX", "chrY") if caller == "cnvpytor" else ("chr1", "chr2")
    regions = [{"chromosome": name, "start": 0, "end": 1_500_000, "expected_copies": None if reason else 2, "reason": reason} for name in chromosomes]
    made = {"schema_version": 1, "caller": caller, "regions": regions,
            "calls": [dict(zip(("chromosome", "start", "end", "type", "copies"), call, strict=True)) for call in calls]}
    assert schema_problems(made, DEPTH_CALLS_SCHEMA) == []
    return made


@pytest.fixture
def merge(run_directory, runtime_image):
    """Run the merge for samples of (documents, reasons). Return the run directory and each callset."""
    def merge(samples):
        files = {"genome.fa.fai": EXAMPLE / "genome.fa.fai", "samples.json": {
            key: {"callers": [made["caller"] for made in documents], "not_assessed": reasons} for key, (documents, reasons) in samples.items()}}
        files |= {f"{key}/{made['caller']}.json": made for key, (documents, _) in samples.items() for made in documents}
        run = run_directory(Path(__file__).with_name("samples.py"), files=files, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-cnv-merge")}, cores=4)
        run.run()
        run.wait()
        found = {key: json.loads((run.results / key / "cnvs.json").read_text()) for key in samples}
        assert all(schema_problems(callset, CNV_CALLSET_SCHEMA) == [] for callset in found.values())
        return run, found
    return merge


def test_calls_are_merged_by_overlap_type_and_chromosome(merge):
    spectre = [("chr1", 100_000, 300_000, "DEL", 1.0), ("chr1", 600_000, 800_000, "DUP", 3.0), ("chr2", 100_000, 300_000, "DEL", 1.0)]
    qdnaseq = [("chr1", 110_000, 150_000, "DEL", 0.9), ("chr1", 250_000, 350_000, "DEL", 1.2), ("chr1", 610_000, 700_000, "DEL", 1.1),
               ("chr1", 751_000, 850_000, "DUP", 2.8), ("chr2", 299_000, 400_000, "DEL", 1.3)]
    _, found = merge({"S1": ([document("spectre", *spectre), document("qdnaseq", *qdnaseq), document("cnvpytor")], {})})
    first, *others = found["S1"]["cnvs"]
    # The second call of QDNAseq shares exactly half of its bases. Every call keeps its own positions and copies.
    assert first == {"id": "depth_DEL_chr1_100000_350000", "chromosome": "chr1", "start": 100_000, "end": 350_000, "type": "DEL", "callers": ["qdnaseq", "spectre"], "calls": [
        {"caller": "qdnaseq", "start": 110_000, "end": 150_000, "copies": 0.9}, {"caller": "qdnaseq", "start": 250_000, "end": 350_000, "copies": 1.2},
        {"caller": "spectre", "start": 100_000, "end": 300_000, "copies": 1.0}]}
    assert [(cnv["chromosome"], cnv["start"], cnv["end"], cnv["type"], cnv["callers"]) for cnv in others] == [
        ("chr1", 600_000, 800_000, "DUP", ["spectre"]), ("chr1", 610_000, 700_000, "DEL", ["qdnaseq"]), ("chr1", 751_000, 850_000, "DUP", ["qdnaseq"]),
        ("chr2", 100_000, 300_000, "DEL", ["spectre"]), ("chr2", 299_000, 400_000, "DEL", ["qdnaseq"])]


def test_every_record_is_one_line_of_evidence(merge, runtime_image, tmp_path):
    """Three callers never look like three votes, and what was not assessed is stated in both files."""
    same = "chr1", 0, 300_000, "DEL", 1.0
    documents = {name: document(name, *calls) for name, calls in {"spectre": [same], "qdnaseq": [same], "cnvpytor": [("chrX", 5000, 50_000, "DUP", None)]}.items()}
    unclear = document("cnvpytor", reason="The number of copies of chrX and chrY is not confident.")
    run, found = merge({"all": ([*documents.values()], {}), "off": ([documents["qdnaseq"], unclear], OFF), "none": ([], OFF | {
        "qdnaseq": "The reference bundle has no qdnaseq_bins.", "cnvpytor": "The reference bundle has no par_regions."})})
    assert {callset["error_mode"] for callset in found.values()} == {"read_depth"}
    assert [cnv["callers"] for cnv in found["all"]["cnvs"]] == [["qdnaseq", "spectre"], ["cnvpytor"]] and found["all"]["not_assessed"] == []
    assert found["off"]["not_assessed"] == [{"caller": "spectre", "reason": OFF["spectre"]}]
    assert {region["reason"] for region in found["off"]["regions"] if region["caller"] == "cnvpytor"} == {"The number of copies of chrX and chrY is not confident."}
    assert found["none"]["cnvs"] == found["none"]["regions"] == [] and len(found["none"]["not_assessed"]) == 3

    def bcftools(sample, arguments):
        for name in ("cnvs.vcf.gz", "cnvs.vcf.gz.tbi"):
            (tmp_path / name).write_bytes((run.results / sample / name).read_bytes())
        return in_image(runtime_image("gwflow-ont-longcalld"), tmp_path, f"bcftools {arguments}")

    fields = r"query -f '%CHROM %POS %END %ALT %SVLEN %ERROR_MODE %CALLERS\n' cnvs.vcf.gz"
    assert bcftools("all", fields).splitlines() == [
        "chr1 1 300000 <DEL> -299999 read_depth qdnaseq,spectre", "chrX 5000 50000 <DUP> 45000 read_depth cnvpytor"]
    # Through the index
    assert bcftools("all", "view --no-header cnvs.vcf.gz chrX:20000-20001").count("\n") == 1
    assert bcftools("none", "view --no-header cnvs.vcf.gz chr1") == ""
    assert '##not_assessed=<ID=spectre,Description="Switched off: its license is \\"unclear\\".">' in bcftools("off", "view --header-only cnvs.vcf.gz")


def test_the_document_of_another_caller_is_refused(run_directory, runtime_image):
    run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-cnv-merge")}, files={"spectre.json": document("qdnaseq")})
    run.run()
    with pytest.raises(AssertionError, match="The merge failed. Its messages can hold findings, so they are in merge.log"):
        run.wait()
    log, = run.path.rglob("merge.log")
    assert "The document of spectre holds the calls of qdnaseq" in log.read_text() and not log.stat().st_mode & 0o007
