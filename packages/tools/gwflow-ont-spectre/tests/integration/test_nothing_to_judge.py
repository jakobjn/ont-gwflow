"""What the Spectre Task retains where Spectre judges nothing: without reads, without heterozygous variants, and in the places of its own lists."""

import gzip
import json
from pathlib import Path

import pytest
from gwflow_ont_samples import DEPTH_CALLS_SCHEMA, schema_problems

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
VARIANTS = gzip.decompress((EXAMPLE / "small_variants.vcf.gz").read_bytes()).decode()
HEADER = VARIANTS[:VARIANTS.index("chr3\t")]


def bins(depth):
    return {"depth.regions.bed.gz": gzip.compress("".join(f"chr3\t{start}\t{start + 1000}\t{depth}\n" for start in range(0, 1_200_000, 1000)).encode()),
            "depth.mosdepth.summary.txt": f"chrom\tlength\tbases\tmean\tmin\tmax\nchr3\t1200000\t{depth * 1_200_000}\t{depth}.00\t{depth}\t{depth}\n"}


@pytest.fixture
def spectre(run_directory, runtime_image):
    def spectre(files):
        files = {name: gzip.compress(text.encode()) if name == "small_variants.vcf.gz" else text for name, text in files.items()}
        run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-spectre")}, files=files)
        run.run()
        run.wait()
        document = json.loads((run.results / "S1/A3/spectre/calls.json").read_text())
        assert schema_problems(document, DEPTH_CALLS_SCHEMA) == []
        return document
    return spectre


@pytest.mark.parametrize("files, reason", [
    (bins(0), "The alignment has no reads on chr1 to chr22."),
    ({"small_variants.vcf.gz": HEADER}, "No small variant shows where the sample has two copies."),
], ids=["no reads", "no variants"])
def test_a_sample_that_spectre_cannot_judge_has_a_reason(spectre, files, reason):
    document = spectre(files)
    assert document["calls"] == []
    assert [region["reason"] for region in document["regions"]] == [reason]


def test_a_place_that_spectre_leaves_out_does_not_look_normal(spectre):
    """Spectre's list has chr3:0-10,000 as a gap, and 12,000-51,000 as a place where many people differ. It leaves out each bin that starts in one of them."""
    regions = spectre({})["regions"]
    assert [(region["start"], region["end"], region["reason"] is None) for region in regions] == [
        (0, 11_000, False), (11_000, 12_000, True), (12_000, 52_000, False), (52_000, 1_200_000, True)]
    assert "Spectre leaves out this place" in regions[0]["reason"]


def test_other_users_cannot_read_what_spectre_prints(run_directory, runtime_image):
    """Its messages can hold calls and the depth of each chromosome."""
    run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-spectre")})
    run.run()
    run.wait()
    holding = [path for path in run.path.rglob("*") if path.is_file() and not path.is_symlink() and b"Spectre enabled" in path.read_bytes()]
    assert [path.name for path in holding] == ["spectre.log"]
    assert not holding[0].stat().st_mode & 0o007


def test_small_variants_without_a_share_of_reads_are_a_mistake(run_directory, runtime_image):
    run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-spectre")},
                        files={"small_variants.vcf.gz": gzip.compress(VARIANTS.replace("GT:VAF", "GT:XX").encode())})
    run.run()
    with pytest.raises(AssertionError, match="Spectre failed. Its messages can hold findings, so they are in spectre.log"):
        run.wait()
    log, = run.path.rglob("spectre.log")
    assert "has no share of reads" in log.read_text()
