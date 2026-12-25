"""What CNVpytor reports for other karyotypes than that of the example, and without reads."""

import json
import re
from pathlib import Path

import pytest
from gwflow_ont_samples import DEPTH_CALLS_SCHEMA, schema_problems
from in_image import alignment
from synthetic_depth import DAMAGE, reads

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
CHROMOSOMES = {"chrX": 400_000, "chrY": 150_000}
# As in the real files, the pseudoautosomal regions start after a gap, are listed in the parts between their gaps, and end anywhere.
PAR = "chrX\t10000\t74021\nchrX\t80030\t80090\nchrX\t80165\t100021\nchrY\t10000\t50021\n"
GAPS = {"chrX": [(0, 10_000), (74_021, 80_030), (80_090, 80_165)], "chrY": [(0, 50_021)]}
SAMPLES = {
    # Two copies of chrX, and a few misplaced reads on chrY. One copy of 60,000 bases is missing.
    "female": ("XX", {"chrX": [(10_000, 74_000, 20), (80_000, 200_000, 20), (200_000, 260_000, 10), (260_000, 400_000, 20)], "chrY": [(50_000, 150_000, 0.5)]}),
    # One of the two copies of 15,000 pseudoautosomal bases is missing. CNVpytor does not always find it in so few bins, unless the depth is high.
    "male": ("XY", {"chrX": [(10_000, 40_000, 100), (40_000, 55_000, 50), (55_000, 74_000, 100), (80_000, 100_000, 100), (100_000, 400_000, 50)], "chrY": [(50_000, 150_000, 50)]}),
    # No variant, and one read in most bins. CNVpytor then takes a wrong depth for normal, and calls most of the chromosome.
    "sparse": ("XX", {"chrX": [(10_000, 74_000, 1), (80_000, 400_000, 1)]}),
    "unclear": ("not_confident", {"chrX": [(10_000, 74_000, 20), (80_000, 200_000, 20), (200_000, 260_000, 5), (260_000, 400_000, 20)], "chrY": [(50_000, 150_000, 8)]}),
    "empty": ("not_confident", {}),
}


FAILED = "CNVpytor failed. Its messages can hold findings, so they are in cnvpytor.log"


def messages(run):
    """What CNVpytor printed. Other users can read the job log, but not this file."""
    log, = run.path.rglob("cnvpytor.log")
    assert not log.stat().st_mode & 0o007
    return log.read_text()


def genome_with_gaps():
    """The genome of the example, with unknown bases in the gaps."""
    sequences = {}
    for record in (EXAMPLE / "genome.fa").read_text().split(">")[1:]:
        name, _, lines = record.partition("\n")
        sequence = lines.replace("\n", "")
        for start, end in GAPS[name]:
            sequence = sequence[:start] + "N" * (end - start) + sequence[end:]
        sequences[name] = "\n".join(sequence[start:start + 100] for start in range(0, len(sequence), 100))
    return "".join(f">{name}\n{lines}\n" for name, lines in sequences.items())


@pytest.fixture
def results(run_directory, runtime_image, tmp_path):
    """The documents of all samples. They share one run, because each needs a few seconds."""
    files = {"profile.toml": EXAMPLE / "profile.toml", "genome.fa.fai": EXAMPLE / "genome.fa.fai", "genome.fa": genome_with_gaps(), "par.bed": PAR}
    files["samples.json"] = {name: {"bam": f"{name}.bam", "karyotype": f"{name}.json"} for name in SAMPLES}
    for name, (sex_chromosomes, depths) in SAMPLES.items():
        directory = tmp_path / name
        directory.mkdir()
        files[f"{name}.bam"], files[f"{name}.bam.bai"] = alignment(
            runtime_image("gwflow-ont-read-qc"), directory, reads(depths), list(CHROMOSOMES.items()))
        # An autosome is unclear in every sample. That says nothing about chrX and chrY.
        reason = "A part of chr9 differs from the rest." + " chrX has 1.6 copies." * (sex_chromosomes == "not_confident")
        files[f"{name}.json"] = {"karyotype": "not_confident", "sex_chromosomes": sex_chromosomes, "reason": reason}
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
        # Parts with nothing but a gap between them are one region, and the gaps at the ends are none.
        places = [("chrX", 10_000, 100_021), ("chrX", 100_021, 400_000), ("chrY", 50_021, 150_000)]
        assert [(region["chromosome"], region["start"], region["end"]) for region in results[name]["regions"]] == places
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
    assert abs(call["start"] - 40_000) <= 2000 and abs(call["end"] - 55_000) <= 2000, call

    # A call stays, but its number of copies would be a guess.
    call, = results["unclear"]["calls"]
    assert (call["chromosome"], call["type"], call["copies"]) == ("chrX", "DEL", None), call
    assert all("not confident." in region["reason"] and "chrX has 1.6 copies." in region["reason"] for region in results["unclear"]["regions"])
    assert [region["reason"] for region in results["male"]["regions"]] == [None] * 3

    assert results["empty"]["calls"] == results["sparse"]["calls"] == []
    assert {region["reason"] for region in results["empty"]["regions"]} == {"The median bin has no reads, so there is no normal depth to compare with."}
    assert "the median bin has 1" in results["sparse"]["regions"][1]["reason"]


def test_a_par_file_without_chry_is_a_mistake(run_directory, runtime_image):
    run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-cnvpytor")}, files={"par.bed": "chrX\t0\t100000\n"})
    run.run()
    with pytest.raises(AssertionError, match=FAILED):
        run.wait()
    assert "par.bed has no region on chrY" in messages(run)


@pytest.mark.parametrize("damage", DAMAGE.values(), ids=DAMAGE)
def test_a_damaged_alignment_fails(run_directory, runtime_image, damage):
    run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-cnvpytor")},
                        files={"alignment.bam": damage((EXAMPLE / "alignment.bam").read_bytes())})
    run.run()
    with pytest.raises(AssertionError, match=FAILED):
        run.wait()
    assert re.search("CNVpytor could not read the whole alignment|file may be truncated", messages(run))
    assert not (run.results / "S1/A3/cnvpytor").exists()
