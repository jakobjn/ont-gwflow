"""Read what each arm cost from the accounting of Slurm. There is no Slurm here, so a stand-in for `sacct` answers in the format of its documentation."""

import json
import re
from pathlib import Path

import pytest
from gwflow_ont_arm_comparison import CPU_HOURS_SCHEMA
from gwflow_ont_samples import schema_problems

# Small Tasks with the names that a campaign has. The real ones need a cluster.
WORKFLOW = """from gwflow import CompositeTask, Task, Workflow, task_template


@task_template
def one(*names):
    task = Task(inputs=[])
    for name in names:
        task.target(name, inputs=[], outputs=[name], cores=1, memory="10m", walltime="00:01:00") << f"echo > {name}"
        task.retain(name, source=task.targets[name].output(name), path=name)
    return task


@task_template
def two():
    composite = CompositeTask(inputs=[])
    composite.task(one("kmc"), alias="count")
    composite.retain("map", source=composite.task(one("map"), alias="map").outputs["map"])
    return composite


gwf = Workflow()
gwf.task(one("reset"), alias="reset", key="HG002", result_dir="reset")
gwf.task(two(), alias="align", key="HG002.A1", result_dir="A1/align")
gwf.task(one("align"), alias="align", key="HG002.A3", result_dir="A3/align")
for arm in ("A1", "A3"):
    gwf.task(one("call"), alias="longcalld", key=f"HG002.{arm}", result_dir=f"{arm}/longcalld")
    gwf.task(one("call"), alias="cutesv_unlimited", key=f"HG002.{arm}", result_dir=f"{arm}/unlimited")
    gwf.task(one("score"), alias="happy", key=f"HG002.{arm}.merge", result_dir=f"{arm}/happy")
"""
CAMPAIGN = {"schema_version": 1, "purpose": "fit", "depth": 30, "seed": 1, "arms": ["A1", "A3"], "genomes": [{"key": "HG002", "runs": []}]}
SACCT = """#!/usr/bin/env python3
import json, sys
from pathlib import Path
arguments = sys.argv[1:]
Path("sacct.json").write_text(json.dumps(arguments))
print(Path("records.txt").read_text(), end="")
"""


@pytest.fixture
def campaign(run_directory, tmp_path):
    """A finished campaign, and its jobs by name. `records` writes what Slurm would say."""
    (tmp_path / "sacct").write_text(SACCT)
    (tmp_path / "sacct").chmod(0o755)
    source = tmp_path / "workflow.py"
    source.write_text(WORKFLOW)
    run = run_directory(source, files={"campaign.json": CAMPAIGN})
    run.env["PATH"] = f"{tmp_path}:{run.env['PATH']}"
    run.run()
    run.wait()
    return run, run.submissions()


def record(number, name, state="COMPLETED", cores=1, seconds=3600, used="30:00.000", directory="/here"):
    """The lines of one job: the allocation, and one of its steps, whose hours are in those of the allocation."""
    return [f"{number}|{name}|{state}|{cores * seconds}|{used}|{directory}", f"{number}.batch|batch|{state}|{cores * seconds}|{used}|"]


def finished(jobs, **changed):
    """Every job took one hour with one core, of which it used a half. `changed` has other values for a job by the last part of its name."""
    return [line for number, (name, submission) in enumerate(jobs.items(), 1) for line in record(number, submission, **changed.get(name.rpartition("__")[2], {}))]


def measured(run, lines, *options):
    run.write("records.txt", "\n".join([*lines, ""]))
    return run.command("gwflow-ont-benchmark", "cpu-hours", "--since", "2027-01-10", *options, check=False)


def rows(run):
    document = json.loads((run.path / "cpu-hours.json").read_text())
    assert schema_problems(document, CPU_HOURS_SCHEMA) == [] and document["limitations"]
    return {(row["genome"], row["arm"], row["steps"]): tuple(row[name] for name in ("jobs", "reserved", "used", "lost_jobs", "lost")) for row in document["rows"]}


def test_only_the_jobs_that_production_would_run_count(campaign):
    run, jobs = campaign
    result = measured(run, finished(jobs, map={"cores": 16, "seconds": 7200, "used": "1-02:30:00"}))
    assert result.returncode == 0, result.stderr
    # Each Task has three jobs: its own, and two of gwflow. The alignment of A1 is a Composite Task with two of them, and two more jobs of gwflow. One of these eight
    # reserved 16 cores for two hours, and used 26.5. The reset, the scorer, and the caller without a limit are not here.
    assert rows(run) == {
        ("HG002", "A1", "alignment"): (8, 7 + 32, 3.5 + 26.5, 0, 0), ("HG002", "A1", "calling"): (3, 3, 1.5, 0, 0),
        ("HG002", "A3", "alignment"): (3, 3, 1.5, 0, 0), ("HG002", "A3", "calling"): (3, 3, 1.5, 0, 0)}
    arguments = json.loads((run.path / "sacct.json").read_text())
    assert "--duplicates" in arguments and "--starttime=2027-01-10" in arguments
    assert not {"-X", "--allocations"} & {*arguments}, "With this option, Slurm says that no job used any time"


def test_jobs_that_ran_twice_are_not_hidden_and_not_mixed_in(campaign):
    run, jobs = campaign
    now = jobs["align__HG002.A3__align"]
    before = re.sub("__[0-9a-f]{32}__[0-9a-f]{32}$", f"__{'a' * 32}__{'b' * 32}", now)
    lines = [
        *finished(jobs),
        *record(900, before, "OUT_OF_MEMORY", cores=16),  # An attempt before this one
        *record([*jobs].index("align__HG002.A3__align") + 1, now, "NODE_FAIL", seconds=1800),  # Slurm started the same job again.
        *record(901, before, "COMPLETED", cores=16, directory="/another/campaign"),
        *record(902, f"align__HG004.A3__align__{'a' * 32}__{'b' * 32}")]
    assert measured(run, lines).returncode == 0
    assert rows(run)["HG002", "A3", "alignment"] == (3, 3, 1.5, 2, 16.5)


def test_a_job_that_slurm_does_not_know_stops_the_sum(campaign):
    run, jobs = campaign
    lines = [line for line in finished(jobs) if jobs["align__HG002.A3__align"] not in line]
    result = measured(run, lines)
    assert result.returncode == 1 and "Slurm has no finished job for align__HG002.A3__align" in result.stderr and "--since" in result.stderr
    assert not (run.path / "cpu-hours.json").exists()


def test_a_campaign_that_has_not_finished_has_no_sum(campaign):
    run, jobs = campaign
    run.write("workflow.py", WORKFLOW + 'gwf.task(one("call"), alias="sv", key="HG002.A3", result_dir="A3/sv")\n')
    result = measured(run, finished(jobs))
    assert result.returncode == 1 and "sv__HG002.A3 has not finished" in result.stderr
