"""What the call Task does with an alignment that is empty, damaged, or of another sample."""

import gzip
import os
import sys
from pathlib import Path

import pytest
from in_image import alignment, in_image

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
sys.path.insert(0, str(EXAMPLE))
from make_alignment import GENOME, records  # noqa: E402

REFERENCES = [(name, len(sequence)) for name, sequence in GENOME.items()]
TASK = "longcalld__S1.A3"


@pytest.fixture
def call(run_directory, runtime_image, tmp_path):
    """Run the example on another alignment. The run directory comes back, whether the job succeeded or not."""
    def call(reads, cut=None, env=(), **options):
        bam, bai = alignment(runtime_image("gwflow-ont-read-qc"), tmp_path, reads, REFERENCES, **options)
        if cut:
            os.truncate(bam, cut(bam.stat().st_size))
        run = run_directory(EXAMPLE, env={"WORKFLOW_SIF": runtime_image("gwflow-ont-longcalld"), **dict(env)},
                            files={"alignment.bam": bam, "alignment.bam.bai": bai})
        run.run()
        return run
    return call


UNALIGNED = [("read", 4, "*", 0, 0, "*", "*", 0, 0, "ACGT" * 100, "I" * 400)]


@pytest.mark.parametrize("reads", [[], UNALIGNED, list(records({"chr1": [[], []]}, []))],
                         ids=["no reads", "no aligned reads", "no variants"])
def test_an_alignment_without_variants_gives_three_empty_callsets(call, runtime_image, tmp_path, reads):
    run = call(reads)
    run.wait()
    for name in ("small", "sv", "mosaic"):
        path = run.results / f"S1/A3/longcalld/{name}.vcf.gz"
        assert gzip.decompress(path.read_bytes()).decode().splitlines()[-1].split("\t")[8:] == ["FORMAT", "S1"]
        for suffix in ("", ".tbi"):
            (tmp_path / f"{name}.vcf.gz{suffix}").write_bytes(Path(f"{path}{suffix}").read_bytes())
        # bcftools reads the file through its index.
        assert in_image(runtime_image("gwflow-ont-longcalld"), tmp_path, f"bcftools view --no-header {name}.vcf.gz chr1") == ""


@pytest.mark.parametrize("cut", [lambda size: size // 2, lambda size: size - 28], ids=["in the middle", "before the end marker"])
def test_a_damaged_alignment_fails_the_job_without_its_messages(call, cut):
    """longcallD itself reports success, and calls variants in the part that it could read."""
    run = call(list(records()), cut)
    with pytest.raises(AssertionError, match="longcallD failed, or could not read the whole alignment") as failure:
        run.wait()
    assert "Processed" not in str(failure.value) and "[E::" not in str(failure.value)
    assert not (run.results / "S1/A3/longcalld").exists()


def test_a_failure_to_sort_does_not_show_a_position_in_the_job_log(call, tmp_path):
    """bcftools names the position of the variant that it cannot read."""
    broken = tmp_path / "bcftools"
    broken.write_text("#!/bin/sh\necho '[E::vcf_parse_format] Invalid character at chr1:1234567' >&2\nexit 255\n")
    broken.chmod(0o755)
    run = call(list(records()), env={"APPTAINER_BIND": f"{broken}:/opt/conda/envs/runtime/bin/bcftools:ro"})
    with pytest.raises(AssertionError, match="could not be sorted. The reason is in sort.log in the work directory of this job") as failure:
        run.wait()
    assert "1234567" not in str(failure.value)


def test_the_alignment_of_another_sample_is_refused(call):
    run = call(list(records()), read_groups=["@RG\tID:R1\tSM:LAB-2"])
    with pytest.raises(AssertionError, match="The read groups of the alignment do not name the sample S1") as failure:
        run.wait()
    assert "LAB-2" not in str(failure.value)
