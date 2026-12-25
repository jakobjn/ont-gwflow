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
REPOSITORY = ROOT.parents[2]
# DeepVariant's image is too large for this check, so a small program stands in for it.
sys.path += [str(REPOSITORY / "tests"), str(REPOSITORY / "scripts")]
from stand_in import image_and_environment  # noqa: E402

GWFLOW = Path(sys.prefix, "bin", "gwflow")
GATED = "calls__S1.A3"
GATE_JOB = "child_12_calls__S1.A3_4_gate__gate"
# The package that has the image of each child. A child in two parts is one of `sv` or `cnv`.
IMAGES = {
    "deepvariant": "deepvariant", "longcalld": "longcalld", "counts": "call-qc", "verdict": "quality-gate", "gate": "quality-gate",
    "sv/sniffles2": "sniffles2", "sv/cutesv": "cutesv", "sv/svpg": "svpg", "sv/consensus": "sv-consensus",
    "cnv/cnvpytor": "cnvpytor", "cnv/merge": "cnv-merge",
}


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
    verdict = work / "results/S1/A3/calls/verdict/verdict.json"

    def run():
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        return attempts()

    first = run()
    assert first.keys() == {GATED, f"{GATED}/sv", f"{GATED}/cnv"} | {f"{GATED}/{child}" for child in IMAGES}
    document = json.loads(verdict.read_text())
    assert document["outcome"] == "pass", document
    assert {check["metric"] for check in document["checks"] if check["provisional"]} == {"chrx_difference_from_karyotype"}
    results = retained(work)
    gwflow("clean", "--delete")
    assert retained(work) == results, "A clean-up removed results of a child, because the composite does not retain them"
    assert run() == first

    # A changed limit repeats the judgment. It calls and counts nothing again.
    profile = work / "profile.toml"
    text = profile.read_text()
    assert "flag_many_snvs = 500" in text
    profile.write_text(text.replace("flag_many_snvs = 500", "flag_many_snvs = 600"))
    again = {name for name, row in status().items() if row["next_action"] != "reuse"}
    assert again == {GATED, f"{GATED}/verdict", f"{GATED}/gate"}, again
    second = run()
    assert {name for name in first if first[name] != second[name]} == again

    # A stop fails the gate, and keeps the verdict and every callset.
    profile.write_text(text.replace("flag_many_snvs = 500", "flag_many_snvs = 5").replace("stop_many_snvs = 1000", "stop_many_snvs = 10"))
    gwflow("run")
    failed = subprocess.run([GWFLOW, "-b", "local", "wait", "--interval", "1", "--timeout", "600"], check=False)
    assert failed.returncode
    logs = subprocess.run([GWFLOW, "-b", "local", "logs", "--stderr", "--no-pager", GATE_JOB], text=True, check=True, stdout=subprocess.PIPE)
    assert "QUALITY STOP: Sample S1 did not pass the variant calling gate" in logs.stdout, logs.stdout
    assert "snvs" not in logs.stdout, "The job log names a check"
    assert json.loads(verdict.read_text())["outcome"] == "stop"
    lost = {str(path) for path in {*results} - {*retained(work)}}
    assert lost <= {"results/S1/A3/calls/gate/versions.json"}, lost
    return {"initial_attempts": first, "changed_attempts": second}


def setup(work):
    shutil.copytree(ROOT / "example", work, dirs_exist_ok=True)
    package = files("gwflow_ont_gated_calls")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    images = {}
    for child, name in IMAGES.items():
        image, needed = image_and_environment(REPOSITORY / f"packages/tools/gwflow-ont-{name}")
        images[child] = str(image)
        os.environ.update(needed)
    tables = {"images": {child: image for child, image in images.items() if "/" not in child}}
    for child, image in images.items():
        if "/" in child:
            stage, name = child.split("/")
            tables.setdefault(f"images.{stage}", {})[name] = image
    with (work / "profile.toml").open("a") as profile:
        for table, entries in tables.items():
            profile.write(f"\n[{table}]\n" + "".join(f'{child} = "{image}"\n' for child, image in entries.items()))
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-gated-calls"),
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
