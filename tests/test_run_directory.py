"""What the shared run-directory harness promises to the tests that use it."""

import os
import shutil
import signal
import subprocess
import sys
import textwrap
import time
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "two_samples"


def manifest(*samples):
    return {"samples": list(samples)}


A = {"key": "A", "reads": "a.txt"}
B = {"key": "B", "reads": "b.txt"}


def test_plan_only_reads_the_planned_tasks_and_runs_nothing(run_directory):
    run = run_directory(SOURCE, files={"run.json": manifest(A, B), "a.txt": "31\n", "b.txt": "35\n"})
    assert run.plan() == {"measure__A": "run", "report__A": "run", "measure__B": "run", "report__B": "run"}
    assert run.plan("*__A") == {"measure__A": "run", "report__A": "run"}
    assert not run.results.exists()


def test_a_blocked_plan_is_reported(run_directory):
    run = run_directory(SOURCE, files={"run.json": manifest(A)})
    assert run.plan("measure__A") == {"measure__A": "blocked"}
    assert run.gwflow("run", "--dry-run", check=False).returncode != 0
    with pytest.raises(AssertionError, match="a.txt"):
        run.run()


def test_unchanged_rerun_submits_nothing_and_a_changed_input_does(run_directory):
    run = run_directory(SOURCE, files={"run.json": manifest(A), "a.txt": "31\n"})
    run.run()
    run.wait()
    assert (run.results / "A/report/report.txt").read_text() == "depth 31\n"
    submitted = run.submissions()
    assert len(submitted) == 6 and all(submitted.values())  # One computation and two lifecycle jobs for each Task

    run.run()
    assert run.submissions() == submitted
    run.write("a.txt", "7\n")
    run.run()
    run.wait()
    assert (run.results / "A/report/report.txt").read_text() == "depth 7\n"
    assert not set(run.submissions().values()) & set(submitted.values())


def test_waiting_on_one_sample_while_the_other_fails(run_directory):
    run = run_directory(SOURCE, files={"run.json": manifest(A, B | {"seconds": 3}), "a.txt": "none\n", "b.txt": "35\n"})
    run.run()
    with pytest.raises(AssertionError, match="no depth in .*a.txt"):
        run.wait("report__A")
    run.wait("report__B")
    assert (run.results / "B/report/report.txt").read_text() == "depth 35\n"
    assert not (run.results / "A/report").exists()
    assert run.status("measure__A")["measure__A"]["state"] == "failed"


def alive(pid):
    try:
        return Path(f"/proc/{pid}/stat").read_text().rpartition(")")[2].split()[0] != "Z"
    except FileNotFoundError:
        return False


def until(condition, seconds=20):
    deadline = time.monotonic() + seconds
    while not condition():
        assert time.monotonic() < deadline, "Timed out"
        time.sleep(0.1)


@pytest.mark.parametrize("ending", ["finish", "raise", "killed"])
def test_workers_and_their_jobs_never_outlive_the_test(tmp_path, ending):
    script = tmp_path / "session.py"
    script.write_text(textwrap.dedent(f"""
        import sys, time
        sys.path.insert(0, {str(HERE)!r})
        from run_directory import RunDirectory
        sample = {{"key": "A", "reads": "a.txt", "seconds": 321}}
        with RunDirectory({str(SOURCE)!r}, files={{"run.json": {{"samples": [sample]}}, "a.txt": "1"}}) as run:
            run.run("measure__A")
            while run.status("measure__A")["measure__A"]["state"] != "running":
                time.sleep(0.2)
            print(run.workers.pid, run.path, flush=True)
            sys.stdin.read()  # Until the test has seen the processes
            if {ending!r} == "raise":
                raise RuntimeError("a failing test")
    """))
    with subprocess.Popen([sys.executable, script], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True) as session:
        workers, path = session.stdout.readline().split()
        until(lambda: len(processes_in(path)) > 1)  # The state is "running" just before the process of the job starts.
        jobs = processes_in(path)
        assert int(workers) in jobs
        if ending == "killed":
            session.send_signal(signal.SIGKILL)
        session.stdin.close()
        session.wait(60)
    until(lambda: not any(map(alive, jobs)))
    if ending == "killed":
        shutil.rmtree(path)
    assert not Path(path).exists()


def processes_in(path):
    return [int(entry.name) for entry in Path("/proc").iterdir() if entry.name.isdigit() and in_directory(entry, path)]


def in_directory(entry, path):
    try:
        return Path(os.readlink(entry / "cwd")).is_relative_to(path)
    except OSError:
        return False


def test_the_location_is_one_setting(run_directory, monkeypatch, tmp_path):
    monkeypatch.setenv("ONT_GWFLOW_RUNS", str(tmp_path))
    assert run_directory(SOURCE, files={"run.json": manifest()}).path.parent == tmp_path
    monkeypatch.setenv("ONT_GWFLOW_RUNS", str(tmp_path / "missing"))
    with pytest.raises(RuntimeError, match=r"Set ONT_GWFLOW_RUNS to a writable directory.*missing"):
        run_directory(SOURCE)


def test_the_btrfs_failure_is_explained(run_directory):
    # The error text of gwflow 1.2.0, raised here on any filesystem.
    run = run_directory(SOURCE, files={"workflow.py": "raise RuntimeError('Attempt record access marker disappeared')"})
    with pytest.raises(AssertionError, match=r"(?s)btrfs.*ONT_GWFLOW_RUNS"):
        run.run()


def test_directories_of_killed_sessions_are_removed_and_live_ones_kept(run_directory, monkeypatch, tmp_path):
    monkeypatch.setenv("ONT_GWFLOW_RUNS", str(tmp_path))
    live = run_directory(SOURCE, files={"run.json": manifest()}).path
    left = tmp_path / "ont-gwflow-left"
    (left / "work").mkdir(parents=True)
    other = tmp_path / "other"
    other.mkdir()
    for path in (live, left, other):
        os.utime(path, (0, 0))
    run_directory(SOURCE, files={"run.json": manifest()})
    assert live.exists() and other.exists() and not left.exists()


def test_a_failed_example_shows_the_end_of_the_named_log_before_cleanup(tmp_path):
    """The example script has already stopped its workers, so only files are left."""
    from run_directory import example_failure_logs

    logs = tmp_path / ".gwf/logs/a/b"
    logs.mkdir(parents=True)
    (logs / "submission.stderr").write_text("See spectre.log in the work directory of this job.\ngwflow: Task S1/cnv target call command failed with exit 1\n")
    (logs / "submission.stdout").write_text("The last progress message")
    (logs / "success.stderr").write_text("Unrelated job")
    staged = tmp_path / "work/S1+cnv/attempt/call/execution/staging"
    staged.mkdir(parents=True)
    (staged / "spectre.log").write_text("Start of a long log\n" + "line\n" * 10000 + "Cause of failure\n")
    (staged / "other.log").write_text("Other file")
    other = tmp_path / "work/S2+cnv/attempt/call/execution/staging"
    other.mkdir(parents=True)
    (other / "spectre.log").write_text("Other sample")

    message = example_failure_logs(tmp_path)
    assert all(text in message for text in ("command failed", "Cause of failure", "The last progress message"))
    assert not any(text in message for text in ("Start of a long log", "Other file", "Other sample", "Unrelated job"))
    assert len(message) < 12000
