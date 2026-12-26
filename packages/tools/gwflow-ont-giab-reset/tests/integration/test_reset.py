"""What the reset Task does with an alignment in its real image. The example's alignment has every kind of record, made from known reads."""

import hashlib
import re
import runpy
import shutil
from pathlib import Path

import pytest
from in_image import in_image

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
MADE = runpy.run_path(EXAMPLE / "make_alignment.py")
GENOME, READS = MADE["invent"]()
PRESENT = 8000 / 1900  # By hand: 16 of the 20 reads have at least Q9, and chr1 has 1900 known bases.


@pytest.fixture
def image(runtime_image):
    return runtime_image("gwflow-ont-giab-reset")


@pytest.fixture
def reset(run_directory, image):
    """Run the example with other values in its profile."""
    def reset(files=None, **changed):
        profile = (EXAMPLE / "profile.toml").read_text()
        for name, value in changed.items():
            profile, count = re.subn(rf"(?m)^{name} = .*$", f"{name} = {value}", profile)
            assert count == 1
        run = run_directory(EXAMPLE, files={"profile.toml": profile, **(files or {})}, env={"WORKFLOW_SIF": image})
        run.run()
        return run
    return reset


@pytest.fixture
def lines(image, tmp_path):
    """The lines of a retained BAM file, with the real samtools."""
    def lines(run, options=""):
        run.wait()
        shutil.copy(run.results / "HG001/reads/R1.bam", tmp_path)
        return in_image(image, tmp_path, f"samtools view --no-PG {options} R1.bam").splitlines()
    return lines


def test_all_reads_come_back_as_the_sequencer_gave_them(reset, lines):
    """Once each, in the direction of sequencing, and with their own tags only."""
    header, records = [], []
    # Just below the present depth of 4.2105263, so that every read stays.
    for line in lines(reset(depth=4.2105), "--with-header"):
        (header if line.startswith("@") else records).append(line)
    assert sorted(record.split("\t") for record in records) == [
        [read["name"], "4", "*", "0", "0", "*", "*", "0", "0", read["bases"], read["qualities"], *read["tags"]] for read in READS]
    kinds = [line.split("\t")[0] for line in header]
    assert "@SQ" not in kinds and kinds.count("@RG") == 1
    assert "\tLB:hg001\t" in "".join(header)
    mark, = (line for line in header if line.startswith("@PG\tID:gwflow-ont-giab-reset\t"))
    assert "Never for a patient" in mark


def test_the_seed_and_the_read_name_choose_the_reads(reset, lines):
    first, again, other, fewer = ([line.split("\t")[0] for line in lines(reset(**changed))]
                                  for changed in ({}, {}, {"seed": 2}, {"depth": 1}))
    assert first == again != other
    assert set(fewer) < set(first), "A lower depth with the same seed keeps a part of the same reads"


@pytest.mark.parametrize("changed, reason", [
    ({"depth": 4.22}, rf"have a depth of {PRESENT:.2f}, so they cannot be downsampled to 4\.22"),
    ({"checksum": f'"md5:{"0" * 32}"'}, rf"Run R1 has the checksum md5:[0-9a-f]{{32}}, but the published file has md5:{'0' * 32}"),
], ids=["more depth than there is", "another file"])
def test_a_wrong_setting_is_refused(reset, changed, reason):
    run = reset(**changed)
    with pytest.raises(AssertionError, match=reason):
        run.wait()
    assert not (run.results / "HG001/reads/R1.bam").exists()


def test_a_damaged_file_with_the_right_checksum_is_refused(reset):
    """This cannot happen with the publisher's checksum, but samtools must neither turn half a file into a smaller genome nor wait forever for the rest."""
    half = (EXAMPLE / "calls.sorted.bam").read_bytes()[:12000]
    run = reset(files={"calls.sorted.bam": half}, checksum=f'"sha256:{hashlib.sha256(half).hexdigest()}"', depth=0.5)
    with pytest.raises(AssertionError, match="was missing EOF block"):
        run.wait()
