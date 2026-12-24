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
GWFLOW = Path(sys.prefix, "bin", "gwflow")
INDEX, ARM = "index__tiny", "align__S1.A2"


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    return {row["name"]: row for row in json.loads(gwflow("status", "--json").stdout)["tasks"]}


def attempts():
    """The attempt of every Task, all of which must be finished."""
    rows = status()
    assert all(row["next_action"] == "reuse" and row["attempt_id"] for row in rows.values()), rows
    return {name: row["attempt_id"] for name, row in rows.items()}


def exercise(work):
    results = work / "results/S1/A2"

    def run():
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        return attempts()

    first = run()
    assert first.keys() == {INDEX, ARM, f"{ARM}/align", f"{ARM}/project"}
    assert json.loads((results / "align/metrics.json").read_text())["aligned_reads"] == 3
    assert json.loads((results / "project/projection.json").read_text())["projected"] == 3
    assert gzip.decompress((results / "project/alignment.bam").read_bytes()).count(b"MMZ") == 3
    gwflow("clean", "--delete")
    assert run() == first

    # Without the pilot, the arm keeps its graph alignment, and only the composite is new.
    profile = work / "profile.toml"
    text = profile.read_text()
    assert "projection = true" in text
    profile.write_text(text.replace("projection = true", "projection = false"))
    actions = {name: row["next_action"] for name, row in status().items()}
    assert actions == {INDEX: "reuse", f"{ARM}/align": "reuse", ARM: "run"}, actions
    second = run()
    assert second[f"{ARM}/align"] == first[f"{ARM}/align"] and second[ARM] != first[ARM]
    assert (results / "align/graph.gaf.gz").stat().st_size
    return {"initial_attempts": first, "changed_attempts": second}


def setup(work):
    shutil.copytree(ROOT / "example", work, dirs_exist_ok=True)
    package = files("gwflow_ont_align_minigraph")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    image = subprocess.run([ROOT.parents[2] / "dev", "image", "gwflow-ont-minigraph"], text=True, check=True,
                           stdout=subprocess.PIPE).stdout.strip()
    os.environ["WORKFLOW_SIF"] = image
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-align-minigraph"),
        "image": image,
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
