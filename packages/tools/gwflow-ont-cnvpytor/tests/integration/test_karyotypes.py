"""What CNVpytor reports for other karyotypes than that of the example, and without reads."""

import json
from pathlib import Path

import pytest
from gwflow_ont_samples import DEPTH_CALLS_SCHEMA, schema_problems
from in_image import alignment
from synthetic_depth import DAMAGE, reads

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
CHROMOSOMES = {"chrX": 400_000, "chrY": 150_000}
# The pseudoautosomal region is the first 100,000 bases of chrX, and the first 50,000 of chrY.
SAMPLES = {
    # Two copies of chrX, and a few misplaced reads on chrY. One copy of 60,000 bases is missing.
    "female": ("XX", {"chrX": [(0, 200_000, 20), (200_000, 260_000, 10), (260_000, 400_000, 20)], "chrY": [(50_000, 150_000, 0.5)]}),
    # One of the two copies of 25,000 pseudoautosomal bases is missing.
    "male": ("XY", {"chrX": [(0, 40_000, 40), (40_000, 65_000, 20), (65_000, 100_000, 40), (100_000, 400_000, 20)], "chrY": [(50_000, 150_000, 20)]}),
    "unclear": ("not_confident", {"chrX": [(0, 200_000, 20), (200_000, 260_000, 5), (260_000, 400_000, 20)], "chrY": [(50_000, 150_000, 8)]}),
    "empty": ("not_confident", {}),
}


@pytest.fixture
def results(run_directory, runtime_image, tmp_path):
    """The documents of all samples. They share one run, because each needs a few seconds."""
    files = {name: EXAMPLE / name for name in ("profile.toml", "genome.fa", "genome.fa.fai", "par.bed")}
    files["samples.json"] = {name: {"bam": f"{name}.bam", "karyotype": f"{name}.json"} for name in SAMPLES}
    for name, (sex_chromosomes, depths) in SAMPLES.items():
        directory = tmp_path / name
        directory.mkdir()
        files[f"{name}.bam"], files[f"{name}.bam.bai"] = alignment(
            runtime_image("gwflow-ont-read-qc"), directory, reads(depths), list(CHROMOSOMES.items()))
        reason = "chrX has 1.6 copies." if sex_chromosomes == "not_confident" else None
        files[f"{name}.json"] = {"sex_chromosomes": sex_chromosomes, "reason": reason}
    run = run_directory(Path(__file__).with_name("samples.py"), files=files, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-cnvpytor")}, cores=4,
                        memory="4g")
    assert run.plan() == {f"cnvpytor__{name}": "run" for name in SAMPLES}
    run.run()
    run.wait()
    found = {name: json.loads((run.results / name / "calls.json").read_text()) for name in SAMPLES}
    assert all(schema_problems(document, DEPTH_CALLS_SCHEMA) == [] for document in found.values())
    return found


def test_the_karyotype_decides_what_is_expected(results):
    def expected(name):
        return [(region["chromosome"], region["expected_copies"]) for region in results[name]["regions"]]

    assert expected("female") == [("chrX", 2), ("chrX", 2), ("chrY", 0)]
    assert expected("male") == [("chrX", 2), ("chrX", 1), ("chrY", 1)]
    assert expected("unclear") == expected("empty") == [("chrX", None), ("chrX", None), ("chrY", None)]

    call, = results["female"]["calls"]
    assert (call["chromosome"], call["type"]) == ("chrX", "DEL") and 0.7 < call["copies"] < 1.3, call
    assert abs(call["start"] - 200_000) <= 2000 and abs(call["end"] - 260_000) <= 2000, call
    assert "no copy" in results["female"]["regions"][2]["reason"]

    # Next to the rest of chrX, which has one copy, one pseudoautosomal copy would look normal.
    call, = results["male"]["calls"]
    assert (call["chromosome"], call["type"]) == ("chrX", "DEL") and 0.7 < call["copies"] < 1.3, call
    assert abs(call["start"] - 40_000) <= 2000 and abs(call["end"] - 65_000) <= 2000, call

    # A call stays, but its number of copies would be a guess.
    call, = results["unclear"]["calls"]
    assert (call["chromosome"], call["type"], call["copies"]) == ("chrX", "DEL", None), call
    assert all("not confident. chrX has 1.6 copies." in region["reason"] for region in results["unclear"]["regions"])

    assert results["empty"]["calls"] == []
    assert all("0.0 reads per bin" in region["reason"] for region in results["empty"]["regions"])


def test_a_par_file_without_chry_is_a_mistake(run_directory, runtime_image):
    run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-cnvpytor")}, files={"par.bed": "chrX\t0\t100000\n"})
    run.run()
    with pytest.raises(AssertionError, match="par.bed has no region on chrY"):
        run.wait()


@pytest.mark.parametrize("damage", DAMAGE.values(), ids=DAMAGE)
def test_a_damaged_alignment_fails(run_directory, runtime_image, damage):
    run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-cnvpytor")},
                        files={"alignment.bam": damage((EXAMPLE / "alignment.bam").read_bytes())})
    run.run()
    with pytest.raises(AssertionError, match="CNVpytor could not read the whole alignment|file may be truncated"):
        run.wait()
    assert not (run.results / "S1/A3/cnvpytor").exists()
