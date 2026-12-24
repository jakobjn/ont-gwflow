"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
import gzip
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path

from gwf.backends.local import get_socket_path

ROOT = Path(__file__).resolve().parents[2]
REPOSITORY = ROOT.parents[2]
# The example reads the synthetic graph and reads of the tool package.
DATA = REPOSITORY / "packages/tools/gwflow-ont-vg-giraffe/example"
GWFLOW = Path(sys.prefix, "bin", "gwflow")
ARM = "align__S1.A1"
CHILDREN = [f"{ARM}/{child}" for child in ("count", "sample", "map")]


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    return {row["name"]: row for row in json.loads(gwflow("status", "--json").stdout)["tasks"]}


def attempts():
    """The attempts of the arm's three children, which must be finished."""
    rows = status()
    assert rows.keys() == {"vg__example", ARM, *CHILDREN}, rows.keys()
    assert all(row["next_action"] == "reuse" for row in rows.values()), rows
    return [rows[child]["attempt_id"] for child in CHILDREN]


def change(work, before, after):
    profile = work / "profile.toml"
    text = profile.read_text()
    assert before in text
    profile.write_text(text.replace(before, after))


def reads(path):
    """The number of records in a BAM file, each of which has one read group."""
    return gzip.decompress(path.read_bytes()).count(b"RGZ")


def exercise(work):
    def run():
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        assert reads(work / "results/align/map/alignment.bam") == reads(work / "reads_1.bam") + reads(work / "reads_2.bam") > 0
        assert (work / "results/align/map/alignment.bam.bai").read_bytes().startswith(b"BAI\1")
        return attempts()

    def retained():
        return {path.relative_to(work / "results/align").as_posix() for path in (work / "results/align").rglob("*") if path.is_file()}

    first = run()
    intermediate = {"count/kmers.kff", "sample/sampled.gbz"}
    assert intermediate <= retained()
    gwflow("clean", "--delete")
    # Only the exposed outputs remain. The sampled graph of a human genome takes a lot of space.
    assert retained() == {"map/alignment.bam", "map/alignment.bam.bai", *(f"{child}/versions.json" for child in ("count", "sample", "map"))}
    assert run() == first and not intermediate & retained()
    change(work, 'memory = "1g"', 'memory = "1100m"')
    assert attempts() == first
    change(work, "num_haplotypes = 16", "num_haplotypes = 4")
    assert status()[ARM]["next_action"] == "run"
    second = run()
    # Counting runs again too, because its counts were cleaned up and sampling needs them.
    assert [old == new for old, new in zip(first, second)] == [False, False, False], (first, second)
    return {"initial_attempts": first, "changed_attempts": second}


def image(package):
    command = [REPOSITORY / "dev", "image", package]
    return subprocess.run(command, text=True, check=True, stdout=subprocess.PIPE).stdout.strip()


def setup(work):
    for name in ("workflow.py", "profile.toml"):
        shutil.copy(ROOT / "example" / name, work)
    for name in ("graph.gbz", "genome.fa.fai", "reads_1.bam", "reads_2.bam"):
        shutil.copy(DATA / name, work)
    os.environ["WORKFLOW_SIF"] = image("gwflow-ont-vg-giraffe")
    package = files("gwflow_ont_align_vg")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-align-vg"),
        "image": os.environ["WORKFLOW_SIF"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", required=True, type=Path, help="Empty or new scratch directory")
    args = parser.parse_args()
    if not __debug__:
        parser.error("The fixture requires Python assertions enabled")
    if platform.system() != "Linux" or platform.machine() != "x86_64" or sys.version_info[:2] != (3, 12):
        parser.error("Use native x86-64 Linux with Python 3.12")
    if not os.access(GWFLOW, os.X_OK):
        parser.error("Install gwflow in the active Python environment")
    work = args.workdir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        parser.error("--workdir must be empty")
    os.chdir(work)
    evidence = setup(work)
    gwflow("config", "set", "backend", "local")
    with (work / "workers.log").open("w") as log:
        worker = subprocess.Popen([GWFLOW, "-b", "local", "workers", "-n", "2", "--max-memory", "4g"],
                                  stdout=log, stderr=subprocess.STDOUT)
        try:
            socket = get_socket_path(str(work))
            deadline = time.monotonic() + 30
            while not socket.is_socket():
                if worker.poll() is not None or time.monotonic() > deadline:
                    raise RuntimeError(f"Local worker startup failed. See {work / 'workers.log'}")
                time.sleep(0.1)
            evidence.update(exercise(work))
        finally:
            worker.terminate()
            worker.wait(timeout=30)
    (work / "fixture-evidence.json").write_text(json.dumps(evidence, indent=2) + "\n")
    print(f"Fixture passed. Results and logs are in {work}")


if __name__ == "__main__":
    main()
