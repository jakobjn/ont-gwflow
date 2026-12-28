"""Drive one gwflow run directory from the command line, as an operator does."""

import contextlib
import fcntl
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from gwf.backends.local import get_socket_path

BIN = Path(sys.prefix, "bin")
# The one setting for where run directories go. The default uses memory, so keep fixtures small.
ROOT_SETTING = "ONT_GWFLOW_RUNS"
DEFAULT_ROOT = "/dev/shm"
BTRFS_ERROR = "access marker disappeared"
BTRFS_HELP = f"""
The released gwflow 1.2.0 fails like this when the run directory is on btrfs, whose directory listings can miss
a new entry. Set {ROOT_SETTING} to a directory on another filesystem, such as {DEFAULT_ROOT}, or install a fixed
gwflow with `./dev gwflow DIRECTORY`.
"""


def environment(**extra):
    """The caller's environment, with this worktree's commands and Python first."""
    path = f"{BIN}{os.pathsep}{os.environ['PATH']}"
    return os.environ | {"PATH": path} | {name: str(value) for name, value in extra.items()}


class RunDirectory:
    """A temporary run directory with its own local workers. Use it as a context manager.

    `source` is a directory whose files are copied in, or a single workflow entry file.
    `files` adds or replaces files. See `write` for the accepted contents.
    `env` holds extra environment variables for the workers and for every command.
    `cores` and `memory` are the budget of the local workers. They limit scheduling, not use.
    """

    def __init__(self, source, *, files=None, env=None, cores=2, memory="2g"):
        self.source = Path(source)
        self.files = files or {}
        self.env = environment(**(env or {}))
        self.budget = ["-n", str(cores), "--max-memory", memory]

    def __enter__(self):
        with contextlib.ExitStack() as stack:
            self.path = stack.enter_context(temporary_directory())
            self.results = self.path / "results"
            if self.source.is_dir():
                shutil.copytree(self.source, self.path, dirs_exist_ok=True)
            else:
                shutil.copy(self.source, self.path / "workflow.py")
            for name, content in self.files.items():
                self.write(name, content)
            self.workers = stack.enter_context(self._start_workers())
            self._stack = stack.pop_all()
        return self

    def __exit__(self, *error):
        return self._stack.__exit__(*error)

    @contextlib.contextmanager
    def _start_workers(self):
        log = self.path / "workers.log"
        with log.open("w") as stream, supervised([BIN / "gwflow", "-b", "local", "workers", *self.budget],
                                                 cwd=self.path, env=self.env, stdout=stream, stderr=stream) as workers:
            socket = get_socket_path(self.path)
            deadline = time.monotonic() + 30
            while not socket.is_socket():
                if workers.poll() is not None or time.monotonic() > deadline:
                    raise RuntimeError(f"The local workers did not start.\n{log.read_text()}")
                time.sleep(0.05)
            yield workers

    def write(self, name, content):
        """Write text or bytes, copy a file given as a Path, or save anything else as JSON."""
        path = self.path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        if isinstance(content, Path):
            shutil.copy(content, path)
        elif isinstance(content, bytes):
            path.write_bytes(content)
        else:
            path.write_text(content if isinstance(content, str) else json.dumps(content, indent=2))
        return path

    def placeholder_image(self):
        """A file that gwflow accepts as a local image as long as nothing runs."""
        return self.write("placeholder.sif", "Good for planning only\n")

    def command(self, *args, check=True):
        """Run an installed command in the run directory and return the completed process."""
        result = subprocess.run(list(map(str, args)), cwd=self.path, env=self.env, text=True, capture_output=True)
        if check and result.returncode:
            raise failure(args, result)
        return result

    def gwflow(self, *args, check=True):
        return self.command("gwflow", "-b", "local", *args, check=check)

    def status(self, *selectors, details=False):
        """The rows of `gwflow status --json` by Task name. Without selectors, all Tasks and their children."""
        report = self.gwflow("status", *selectors, "--json", *(["--details"] if details else []))
        return {row["name"]: row for row in json.loads(report.stdout)["tasks"]}

    def plan(self, *selectors):
        """What `gwflow run` would do with each Task, such as run, reuse, or blocked. Submits nothing."""
        return {name: row["next_action"] for name, row in self.status(*selectors).items()}

    def dependencies(self):
        """The names of the Tasks that each Task depends on directly, from the preview of `gwflow run`. Submits nothing."""
        preview = self.gwflow("run", "--dry-run").stdout
        found = re.findall(r"^Task (\S+)(?: depends on (.+))?$", preview.split("\nRun preview")[0], flags=re.MULTILINE)
        return {name: set(needed.split(", ")) - {""} for name, needed in found}

    def submissions(self, *selectors):
        """The latest submission of every job. It stays the same when a run submits nothing."""
        return {job["name"]: job["submission_name"]
                for row in self.status(*selectors, details=True).values() for job in row["jobs"]}

    def run(self, *selectors):
        return self.gwflow("run", *selectors)

    def wait(self, *selectors, timeout=300):
        """Wait for the selected Tasks and what they need. On a failure, raise with the logs of the failed jobs.

        The limit is only for jobs that hang. On a busy machine, a test that needs 12 seconds alone has taken more than two minutes.

        gwflow stops waiting at the first failure in the selection. When one sample may fail,
        select the Tasks of the sample that you want to check.
        """
        result = self.gwflow("wait", *selectors, "--interval", "1", "--timeout", timeout, check=False)
        if result.returncode:
            raise failure(["gwflow", "wait", *selectors], result, self.failure_logs())

    def failure_logs(self):
        """The error output of every failed job. Jobs that never started have none."""
        failed = [job["name"] for row in self.status(details=True).values() for job in row["jobs"]
                  if job["state"] == "failed"]
        logs = []
        for name in failed:
            stderr = self.gwflow("logs", "--stderr", "--no-pager", name, check=False).stdout
            if stderr.strip():
                logs.append(f"--- {name}\n{stderr[-8192:]}\n{named_logs(self.path, stderr)}")
        return "".join(logs)


def tail(path):
    """Bound the output even if a program printed something for each read."""
    if not path.is_file() or path.is_symlink():
        return ""
    with path.open("rb") as stream:
        stream.seek(max(0, path.stat().st_size - 8192))
        return "\n".join(stream.read().decode(errors="replace").splitlines()[-40:])


def named_logs(directory, stderr):
    """Only for the invented samples in these tests. A failed target leaves its files in staging."""
    names = set(re.findall(r"\b[\w.-]+\.log\b", stderr))
    job = re.search(r"Task ([\w./-]+) target ([\w.-]+) ", stderr)
    if not names or not job or job[1] in (".", "..") or job[2] in (".", ".."):
        return ""
    task, target = job.groups()
    work = directory / "work" / task.replace("/", "+")
    logs = []
    # gwflow leaves a directory for each attempt, and within each target one for each execution.
    for path in work.glob(f"*/{target}/*/staging/*.log"):
        if path.name in names and path.resolve().is_relative_to(directory.resolve()) and (text := tail(path)):
            logs.append(f"--- {path.relative_to(directory)}\n{text}\n")
    return "".join(logs)


def example_failure_logs(directory):
    """The example has stopped the workers. Read the job files directly, skipping the aliases that point to them."""
    logs = [tail(directory / "workers.log")]
    for path in sorted((directory / ".gwf/logs").rglob("*.stderr")):
        error = tail(path)
        if re.search(r"gwflow:|failed|error", error, re.IGNORECASE):
            logs.extend([f"--- {path.name}", tail(path.with_suffix(".stdout")), error, named_logs(directory, error)])
    return "\n".join(filter(None, logs))


def failure(command, result, logs=""):
    output = f"{result.stdout}{result.stderr}{logs}"
    return AssertionError(f"{' '.join(map(str, command))} exited with {result.returncode}\n{output}"
                          f"{BTRFS_HELP if BTRFS_ERROR in output else ''}")


@contextlib.contextmanager
def supervised(command, *, orphan_signal="TERM", **options):
    """Start a process that ends with this block, or with this process if it is killed."""
    process = subprocess.Popen(["setpriv", "--pdeathsig", orphan_signal, *command], start_new_session=True, **options)
    try:
        yield process
    finally:
        # gwflow's workers end their running jobs when they are asked to stop.
        for number in (signal.SIGTERM, signal.SIGKILL):
            with contextlib.suppress(ProcessLookupError):
                os.killpg(process.pid, number)
            with contextlib.suppress(subprocess.TimeoutExpired):
                process.wait(20)
                break


@contextlib.contextmanager
def temporary_directory():
    """Create a directory under the configured root, and remove it afterwards."""
    root = Path(os.environ.get(ROOT_SETTING) or DEFAULT_ROOT)
    remove_leftovers(root)
    try:
        path = Path(tempfile.mkdtemp(prefix="ont-gwflow-", dir=root))
    except OSError as error:
        raise RuntimeError(f"Set {ROOT_SETTING} to a writable directory. {error}") from error
    owner = os.open(path, os.O_RDONLY)
    fcntl.flock(owner, fcntl.LOCK_EX)
    try:
        yield path
    finally:
        shutil.rmtree(path)
        os.close(owner)


def remove_leftovers(root):
    """Remove the directories of killed test runs, because the default root uses memory."""
    for path in root.glob("ont-gwflow-*"):
        with contextlib.suppress(OSError):
            descriptor = os.open(path, os.O_RDONLY)
            try:
                fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
                if time.time() - path.stat().st_mtime > 60:  # Its owner may be about to lock a new one.
                    shutil.rmtree(path)
            finally:
                os.close(descriptor)
