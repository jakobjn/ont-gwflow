"""What the intake Task does with delivered files in its real image."""

import hashlib
import json
import os
import subprocess
from pathlib import Path

import pytest
import synthetic_reads as synthetic
from gwflow_ont_read_intake import ReadSet, inspect, samtools_command
from gwflow_ont_samples import READ_METRICS_SCHEMA, schema_problems

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
RUN = synthetic.run_id(1)
GROUP = synthetic.read_group(RUN)


@pytest.fixture
def samtools(runtime_image):
    """Run the real samtools on some bytes."""
    command = samtools_command(runtime_image("gwflow-ont-read-intake"))
    return lambda content, *args: subprocess.run([*command, *args, "-"], input=content, stdout=subprocess.PIPE, check=True).stdout


@pytest.fixture
def intake(run_directory, runtime_image):
    """Deliver files in a new run directory, with the identity that `validate` would give them."""
    image = runtime_image("gwflow-ont-read-intake")

    def deliver(files):
        run = run_directory(EXAMPLE, files=files, env={"WORKFLOW_SIF": image})
        entries, found = [], ReadSet()
        for name, content in files.items():
            entry = {"format": "uCRAM" if name.endswith(".cram") else "uBAM", "sha256": hashlib.sha256(content).hexdigest()}
            inspection = inspect(run.path / name, **entry, names=lambda name: None, samtools=samtools_command(image))
            assert not inspection.problems, inspection.problems
            entries.append({"path": name} | entry)
            found += inspection.records
        run.write("run.json", {"key": "R1", "run_id": RUN, "sequencer_software": "MinKNOW 25.09.16",
                               "basecall_model": synthetic.MODEL, "modified_base_model": synthetic.MODIFIED,
                               "files": entries, "records": found.identity()})
        return run
    return deliver


def finished(run):
    run.run()
    run.wait()
    return run.results / "intake"


def reads_with_qualities(*qualities, **options):
    return [synthetic.with_quality(read, quality)
            for read, quality in zip(synthetic.make_reads(1, len(qualities), GROUP, **options), qualities)]


def test_reads_below_the_cut_off_are_removed_and_the_others_are_unchanged(intake, samtools):
    reads = reads_with_qualities(14.5, 8.99, 9.0, 1.0, 50.0, 9.01)
    files = {"pass.bam": synthetic.ubam(reads[:4], GROUP), "fail.bam": synthetic.ubam(reads[4:], GROUP)}
    kept = samtools((finished(intake(files)) / "reads.bam").read_bytes(), "view").splitlines()
    delivered = [line for content in files.values() for line in samtools(content, "view").splitlines()]
    assert kept == [delivered[index] for index in (0, 2, 4, 5)]
    assert all(b"\tMM:Z:" in line and b"\tML:B:C" in line and b"\tRG:Z:" in line for line in kept)


def test_every_read_group_is_kept_once_with_its_first_description(intake, samtools):
    later = synthetic.read_group(RUN, tm="adapter,primer")  # A part that was basecalled after the run
    other = synthetic.read_group(RUN, ID=f"{RUN}_other")
    files = {f"{number}.bam": synthetic.ubam(synthetic.make_reads(number, 2, groups[-1]), *groups)
             for number, groups in enumerate([[GROUP], [later], [GROUP, other]])}
    filtered = (finished(intake(files)) / "reads.bam").read_bytes()
    header = samtools(filtered, "view", "--header-only", "--no-PG").decode().splitlines()
    assert header == ["@HD\tVN:1.6\tSO:unknown", GROUP, "@PG\tID:basecaller\tPN:dorado\tVN:1.1.1", other]
    assert len(samtools(filtered, "view").splitlines()) == 6


def test_the_metrics_describe_the_reads_before_and_after_the_filter(intake):
    reads = reads_with_qualities(5.0, 9.0, 12.25, 20.5, 8.5, lengths=[100, 200, 300, 400, 500])
    metrics = json.loads((finished(intake({"reads.bam": synthetic.ubam(reads, GROUP)})) / "metrics.json").read_text())
    assert schema_problems(metrics, READ_METRICS_SCHEMA) == []
    assert metrics == {
        "schema_version": 1,
        "run_id": RUN,
        "min_read_quality": 9.0,
        "before_filter": {
            "reads": 5, "bases": 1500, "read_n50": 400, "median_read_quality": 9.0,
            "by_length": [{"from": length, "reads": 1, "bases": length} for length in (100, 200, 300, 400, 500)],
            "by_quality": [{"from": quality, "reads": 1, "bases": bases} for quality, bases in (
                (5.0, 100), (8.5, 500), (9.0, 200), (12.2, 300), (20.5, 400))],
        },
        "after_filter": {
            "reads": 3, "bases": 900, "read_n50": 300, "median_read_quality": 12.2,
            "by_length": [{"from": length, "reads": 1, "bases": length} for length in (200, 300, 400)],
            "by_quality": [{"from": quality, "reads": 1, "bases": bases} for quality, bases in (
                (9.0, 200), (12.2, 300), (20.5, 400))],
        },
    }


def test_a_run_without_good_reads_gives_an_empty_file_and_metrics_of_zero(intake, samtools):
    results = finished(intake({"reads.bam": synthetic.ubam(reads_with_qualities(8.0, 5.0), GROUP)}))
    metrics = json.loads((results / "metrics.json").read_text())
    assert schema_problems(metrics, READ_METRICS_SCHEMA) == []
    assert metrics["before_filter"]["reads"] == 2
    assert metrics["after_filter"] == {"reads": 0, "bases": 0, "read_n50": 0, "median_read_quality": 0,
                                       "by_length": [], "by_quality": []}
    filtered = (results / "reads.bam").read_bytes()
    assert samtools(filtered, "view") == b"" and GROUP.encode() in samtools(filtered, "view", "--header-only")


def test_a_run_has_the_same_identity_and_results_as_ubam_and_as_ucram(intake, samtools):
    content = synthetic.ubam(reads_with_qualities(14.5, 8.0, 9.0), GROUP)
    results, identities = [], []
    for files in ({"reads.bam": content}, {"reads.cram": samtools(content, "view", "--cram", "--no-PG")}):
        run = intake(files)
        identities.append(json.loads((run.path / "run.json").read_text())["records"])
        folder = finished(run)
        lines = samtools((folder / "reads.bam").read_bytes(), "view").splitlines()
        results.append([sorted(line.split(b"\t")) for line in lines]  # CRAM moves the RG tag to the end.
                       + [json.loads((folder / name).read_text()) for name in ("metrics.json", "records.json")])
    assert identities[0] == identities[1] == results[0][-1]
    assert results[0] == results[1] and len(results[0]) == 4


def test_the_run_id_the_models_and_the_reads_identify_a_run(intake):
    run = intake({"reads.bam": synthetic.ubam(reads_with_qualities(14.5, 9.0), GROUP)})
    finished(run)
    entry = json.loads((run.path / "run.json").read_text())
    assert run.plan() == {"intake__example": "reuse"}
    records = entry["records"]
    for changed in ({"run_id": synthetic.run_id(2)}, {"basecall_model": "dna_r10.4.1_e8.2_400bps_hac@v5.2.0"},
                    {"modified_base_model": f"{synthetic.MODEL}_5mC_5hmC@v2"}, {"records": records | {"digest": "0" * 64}}):
        run.write("run.json", entry | changed)
        assert run.plan() == {"intake__example": "run"}, changed
    run.write("run.json", entry | {"key": "R2", "sequencer_software": "MinKNOW 26.01.1"})
    assert run.plan() == {"intake__example": "reuse"}


def test_the_task_fails_when_the_reads_are_not_the_validated_ones(intake):
    files = {f"{number}.bam": synthetic.ubam(synthetic.make_reads(number, 2, GROUP), GROUP) for number in (1, 2)}
    run = intake(files)
    run.write("2.bam", files["1.bam"])
    run.run()
    with pytest.raises(AssertionError, match="The delivered reads are not the ones that were validated"):
        run.wait()
    assert not (run.results / "intake").exists()


def test_the_reads_of_another_task_are_filtered_like_delivered_ones(intake, run_directory, runtime_image):
    """The benchmark makes its reads in a Task, so `validate` cannot have seen them."""
    content = synthetic.ubam(reads_with_qualities(14.5, 8.99, 9.0), GROUP)
    prepared = run_directory(Path(__file__).with_name("prepared.py"), files={"reads.bam": content},
                             env={"WORKFLOW_SIF": runtime_image("gwflow-ont-read-intake")})
    delivered = finished(intake({"reads.bam": content}))
    results = finished(prepared)
    assert (results / "reads.bam").read_bytes() == (delivered / "reads.bam").read_bytes()
    assert (results / "records.json").read_bytes() == (delivered / "records.json").read_bytes()
    metrics = [json.loads((path / "metrics.json").read_text()) for path in (results, delivered)]
    assert metrics[0] == metrics[1] | {"run_id": "run-1"}


@pytest.fixture
def usual_umask():
    """The umask of most clusters. It alone lets every user read new files."""
    before = os.umask(0o022)
    yield
    os.umask(before)


def test_other_users_cannot_read_the_work_files(usual_umask, intake):
    """The reads and the metrics of a person stay in work/ until a clean-up."""
    run = intake({"reads.bam": synthetic.ubam(synthetic.make_reads(1, 3, GROUP), GROUP)})
    finished(run)
    modes = {path.name: path.stat().st_mode & 0o777 for path in (run.path / "work").rglob("*") if path.is_file() and not path.is_symlink()}
    assert {"reads.bam", "metrics.json", "records.json"} <= modes.keys()
    assert {name: oct(mode) for name, mode in modes.items() if mode & 0o007} == {}
