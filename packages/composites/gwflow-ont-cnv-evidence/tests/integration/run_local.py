"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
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
EVIDENCE = "cnv__S1.A3"
# The package that has the image of each child
IMAGES = {"coverage": "mosdepth", "spectre": "spectre", "qdnaseq": "qdnaseq", "cnvpytor": "cnvpytor", "merge": "cnv-merge"}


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


def retained(work):
    return sorted(path.relative_to(work) for path in (work / "results").rglob("*") if path.is_file())


def exercise(work):
    def run():
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        return attempts(), json.loads((work / "results/S1/A3/cnv/merge/cnvs.json").read_text())

    # One of the two copies of 200,000 bases on chr3 is missing, and all of 30,000 bases on the one chrX of this sample.
    first, callset = run()
    assert first.keys() == {EVIDENCE} | {f"{EVIDENCE}/{child}" for child in IMAGES}
    both, alone = callset["cnvs"]
    assert (both["chromosome"], both["type"], both["callers"]) == ("chr3", "DEL", ["qdnaseq", "spectre"]), both
    assert abs(both["start"] - 500_000) <= 10_000 and abs(both["end"] - 700_000) <= 10_000, both
    assert (alone["chromosome"], alone["type"], alone["callers"]) == ("chrX", "DEL", ["cnvpytor"]), alone
    assert callset["not_assessed"] == [] and callset["error_mode"] == "read_depth", callset
    results = retained(work)
    gwflow("clean", "--delete")
    assert retained(work) == results, "A clean-up removed results of a child, because the composite does not retain them"
    assert run() == (first, callset)

    # Without Spectre, the other callers keep their results, and the callset says what was not assessed.
    profile = work / "profile.toml"
    text = profile.read_text()
    assert "with_spectre = true" in text
    profile.write_text(text.replace("with_spectre = true", "with_spectre = false"))
    actions = {name: row["next_action"] for name, row in status().items()}
    assert actions == {EVIDENCE: "run", f"{EVIDENCE}/merge": "run", f"{EVIDENCE}/qdnaseq": "reuse", f"{EVIDENCE}/cnvpytor": "reuse"}, actions
    second, callset = run()
    assert [cnv["callers"] for cnv in callset["cnvs"]] == [["qdnaseq"], ["cnvpytor"]], callset
    assert [entry["caller"] for entry in callset["not_assessed"]] == ["spectre"], callset
    return {"initial_attempts": first, "changed_attempts": second}


def setup(work):
    shutil.copytree(ROOT / "example", work, dirs_exist_ok=True)
    package = files("gwflow_ont_cnv_evidence")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    images = {child: subprocess.run([ROOT.parents[2] / "dev", "image", f"gwflow-ont-{name}"], text=True, check=True,
                                    stdout=subprocess.PIPE).stdout.strip() for child, name in IMAGES.items()}
    with (work / "profile.toml").open("a") as profile:
        profile.write("\n[images]\n" + "".join(f'{child} = "{image}"\n' for child, image in images.items()))
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-cnv-evidence"),
        "images": images,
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
