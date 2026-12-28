"""What the gate does with invented samples and the real tools: good, unusable, and special ones."""

import json
import re
from pathlib import Path

import pytest
from synthetic_sample import FEMALE, MALE, Genome, Person, delivery

ENTRY = Path(__file__).with_name("samples.py")
PROFILE = Path(__file__).resolve().parents[2] / "example/profile.toml"
IMAGES = {"align": "minimap2", "read_qc": "read-qc", "contamination": "verifybamid2", "depth": "mosdepth",
          "karyotype": "karyotype", "verdict": "quality-gate", "gate": "quality-gate"}
GENOME = Genome.invent(1)
MAN, WOMAN = Person(GENOME, "a", MALE), Person(GENOME, "b", FEMALE)
MAN_WITH_TRISOMY = Person(GENOME, "c", MALE | {"chr21": 3})
REFERENCES = {"genome.fa": GENOME.fasta(), "genome.fa.fai": GENOME.fai(), "windows.bed": GENOME.windows()} | {
    f"panel.{suffix}": text for suffix, text in GENOME.panel().items()}


@pytest.fixture
def register(run_directory, runtime_image):
    """A run directory with samples, each given by its reads."""
    def register(samples, *, all_references=True):
        files = REFERENCES | {"profile.toml": PROFILE, "samples.json": dict.fromkeys(samples, all_references)}
        for number, (key, reads) in enumerate(samples.items()):
            files[f"{key}.bam"], files[f"{key}.json"] = delivery(reads, run=number, laboratory_id=f"LAB-{number}")
        run = run_directory(ENTRY, files=files, cores=3, memory="3g")
        run.write("images.json", {child: str(runtime_image(f"gwflow-ont-{name}")) for child, name in IMAGES.items()})
        return run
    return register


def verdict(run, key):
    """The outcome of a sample, its checks that did not pass, and its mean depth."""
    document = json.loads((run.results / f"{key}/A3/verdict/verdict.json").read_text())
    # The pipeline cannot see that a sample was swapped, and has no limit for the depth. Every verdict must say so.
    for limitation in ("does not verify the identity of the sample", "sets no minimum depth"):
        assert limitation in " ".join(document["limitations"])
    depth, = (metric for metric in document["information"] if metric["metric"] == "mean_depth")
    return document["outcome"], {check["metric"]: (check["outcome"], check["value"]) for check in document["checks"]
                                 if check["outcome"] != "pass"}, depth["reason"] or depth["value"]


def test_only_the_unusable_samples_stop(register):
    run = register({
        "man": MAN.reads(),
        "woman": WOMAN.reads(depth=2),
        "trisomy": MAN_WITH_TRISOMY.reads(),
        "empty": [],
    })
    run.run()
    with pytest.raises(AssertionError, match="QUALITY STOP: Sample empty did not pass the alignment gate"):
        run.wait("align__empty.A3")
    run.wait("use__man", "use__woman", "use__trisomy", timeout=300)

    assert verdict(run, "man") == ("pass", {}, 10)
    assert verdict(run, "woman") == ("pass", {}, 4)
    assert verdict(run, "trisomy")[:2] == ("flag", {"karyotype": ("flag", "47,XY,+21")})
    # The reviewer sees the copies of every chromosome, and whether they differ along it.
    document = json.loads((run.results / "trisomy/A3/verdict/verdict.json").read_text())
    copies = {entry["metric"]: entry["value"] for entry in document["information"] if entry["metric"].endswith("_copies")}
    assert len(copies) == 24
    assert re.fullmatch(r"median (3|2\.9\d*|3\.0\d*), 25% quantile \d\S*, 75% quantile \d\S*", copies["chr21_copies"]), copies
    outcome, checks, depth = verdict(run, "empty")
    assert (outcome, depth) == ("stop", 0)
    assert {name for name, check in checks.items() if check == ("stop", 0)} == {"aligned_reads", "read_n50"}
    assert {name for name, check in checks.items() if check == ("not_assessed", None)} == {"contamination", "karyotype"}
    assert not (run.results / "empty/use").exists()
    assert_nothing_private_is_readable(run)
    # The name of the job holds the key of the sample. So a log that differs says who has a finding.
    for child in ("karyotype", "verdict", "gate"):
        assert job_logs(run, "man", child) == job_logs(run, "trisomy", child)
    assert any("verdict.json" in log for log in job_logs(run, "man", "gate"))


def job_logs(run, key, child):
    """Both streams of every job of a child, without the key of the sample."""
    task = f"align__{key}.A3/{child}"
    return [run.gwflow("logs", *stream, "--no-pager", job["name"]).stdout.replace(key, "KEY")
            for job in run.status(task, details=True)[task]["jobs"] for stream in ([], ["--stderr"])]


def assert_nothing_private_is_readable(run):
    """No file that every user can read holds reads, a finding, or an ID of the laboratory, whatever directory it is in."""
    private = [b"47,XY,+21", b"% quantile 1", b"% quantile 2", b"% quantile 3", b"Intended Sample", b"LAB-"]
    written = [path for path in run.path.rglob("*") if path.is_file() and not path.is_symlink()
               and path.relative_to(run.path).parts[0] in (".gwf", "work", "results")]
    readable = [path for path in written if path.stat().st_mode & 0o004]
    assert any(b"QUALITY STOP" in path.read_bytes() for path in readable), "The job logs are closed, so this test shows nothing"
    leaks = [str(path.relative_to(run.path)) for path in readable
             if path.suffix == ".bam" or any(text in path.read_bytes() for text in private)]
    assert leaks == []


def test_checks_without_reference_files_are_not_assessed(register):
    run = register({"S1": MAN.reads()}, all_references=False)
    run.run()
    run.wait("use__S1", timeout=300)
    assert verdict(run, "S1") == ("flag", dict.fromkeys(["contamination", "karyotype"], ("not_assessed", None)),
                                  "The reference bundle has no depth_regions.")
    document = json.loads((run.results / "S1/A3/karyotype/karyotype.json").read_text())
    assert (document["karyotype"], document["reason"]) == ("not_confident", "The reference bundle has no depth_regions.")


def test_every_check_is_a_task_of_its_own_and_a_later_task_needs_the_whole_composite(register):
    run = register({"S1": MAN.reads()})
    children = {f"align__S1.A3/{child}" for child in IMAGES}
    assert run.plan() == dict.fromkeys({"index", "align__S1.A3", "use__S1"} | children, "run")
    dependencies = run.dependencies()
    # `use` reads only the BAM file, but gets it from the composite, which is complete only after the gate.
    assert dependencies["use__S1"] == {"align__S1.A3"}
    assert dependencies["align__S1.A3"] == children | {"index"}
    checks = {f"align__S1.A3/{child}" for child in ("read_qc", "contamination", "depth", "karyotype")}
    assert dependencies["align__S1.A3/verdict"] == checks and dependencies["align__S1.A3/gate"] == {"align__S1.A3/verdict"}


def test_a_broken_metrics_file_stops_one_sample_before_the_gate(register):
    run = register({"broken": MAN.reads(), "good": MAN.reads()}, all_references=False)
    run.write("broken.json", {"schema_version": 99})
    run.run()
    with pytest.raises(AssertionError, match="The read metrics have schema version 99"):
        run.wait("align__broken.A3")
    run.wait("use__good")
    assert run.status("align__broken.A3/read_qc")["align__broken.A3/read_qc"]["state"] == "failed"
    assert not (run.results / "broken/A3/verdict/verdict.json").exists()
    assert not (run.results / "broken/use").exists()
    assert (run.results / "good/use/used.txt").is_file()
