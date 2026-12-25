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
TASK = "sv_evidence__S1.A3"
TOOLS = {"sniffles2": "sniffles2", "cutesv": "cutesv", "svpg": "svpg", "consensus": "sv-consensus"}  # The package of each child
# The variants of tests/synthetic_svs.py, as (chromosome, position, type, and the callers that support it).
ALL = "sniffles2", "cutesv", "svpg", "longcalld"
CONSENSUS = [
    ("chr1", 4000, "DEL", ALL), ("chr1", 7500, "INS", ALL),
    # The duplication, which cuteSV rejects itself, and which SVPG calls as an insertion 610 bases away
    ("chr1", 11000, "DUP", ("sniffles2",)), ("chr1", 11610, "INS", ("svpg",)),
    ("chr1", 16006, "INV", ("sniffles2", "cutesv")),
    # The two junctions of the translocation
    ("chr1", 26000, "BND", ("cutesv",)), ("chr1", 26001, "BND", ("cutesv",)),
    ("chr2", 2999, "DEL", ALL), ("chrX", 5000, "DEL", ALL), ("chrY", 4000, "INS", ALL),
]


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    return {row["name"]: row for row in json.loads(gwflow("status", "--json").stdout)["tasks"]}


def exercise(work):
    results = work / "results/S1/A3/sv"

    def run(expected):
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        lines = gzip.decompress((results / "consensus/consensus.vcf.gz").read_bytes()).decode().splitlines()
        assert [variant(line.split("\t")) for line in lines if not line.startswith("#")] == expected
        rows = status()
        assert all(row["next_action"] == "reuse" and row["attempt_id"] for row in rows.values()), rows
        return {name: row["attempt_id"] for name, row in rows.items()}

    first = run(CONSENSUS)
    assert first.keys() == {TASK, *(f"{TASK}/{child}" for child in TOOLS)}
    for caller in ("sniffles2", "cutesv", "svpg"):
        assert gzip.decompress((results / caller / "sv.vcf.gz").read_bytes()).count(b"PASS") >= 6
    gwflow("clean", "--delete")
    assert run(CONSENSUS) == first

    # Another way to combine the calls does not call them again.
    profile = work / "profile.toml"
    before, after = profile.read_text().split("[parameters.consensus]\n")
    profile.write_text(f"{before}[parameters.consensus]\n{after.replace('min_sv_length = 50', 'min_sv_length = 130')}")
    second = run([call for call in CONSENSUS if call[:2] != ("chr2", 2999)])
    assert {name for name in first if first[name] != second[name]} == {TASK, f"{TASK}/consensus"}
    return {"initial_attempts": first, "changed_attempts": second}


def variant(record):
    fields = dict(field.partition("=")[::2] for field in record[7].split(";"))
    return record[0], int(record[1]), fields["SVTYPE"], tuple(caller for caller in ALL if caller.upper() in fields)


def setup(work):
    shutil.copytree(ROOT / "example", work, dirs_exist_ok=True)
    package = files("gwflow_ont_sv_evidence")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    images = {child: subprocess.run([ROOT.parents[2] / "dev", "image", f"gwflow-ont-{tool}"], text=True, check=True,
                                    stdout=subprocess.PIPE).stdout.strip() for child, tool in TOOLS.items()}
    os.environ["WORKFLOW_IMAGES"] = json.dumps(images)
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-sv-evidence"),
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
