"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
import hashlib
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
TASK = "happy__HG001.example"


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    row, = json.loads(gwflow("status", TASK, "--json").stdout)["tasks"]
    return row


def exercise(work):
    def run():
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        for scorer, tool in (("happy", "hap.py with vcfeval"), ("vcfdist", "vcfdist")):
            results = work / "results/HG001" / scorer
            document = json.loads((results / "scores.json").read_text())
            assert document["scorer"] == tool, document
            # test_scores.py compares all counts with values that were worked out by hand.
            indels = next(row for row in document["rows"] if (row["stratum"], row["type"]) == ("all", "INDEL"))
            found = 6 if tool.startswith("hap.py") else 7  # Two different alleles at one site count once for hap.py, and twice for vcfdist.
            assert (indels["truth_tp"], indels["truth_fn"], indels["calls_tp"], indels["calls_fp"]) == (found, 0, found, 1), indels
            assert json.loads((results / "versions.json").read_text()) == {"hap.py": "0.3.15", "rtg-tools": "3.12.1", "vcfdist": "2.6.4"}
        row = status()
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        return row["attempt_id"]

    first = run()
    gwflow("clean", TASK, "--delete")
    assert status()["next_action"] == "reuse"
    assert run() == first
    profile = work / "profile.toml"
    profile.write_text(profile.read_text().replace("min_sv_length = 50", "min_sv_length = 49"))
    assert status()["next_action"] == "run"
    gwflow("run", TASK)
    gwflow("wait", TASK, "--interval", "1", "--timeout", "600")
    indels = next(row for row in json.loads((work / "results/HG001/happy/scores.json").read_text())["rows"] if row["type"] == "INDEL")
    assert indels["truth_tp"] == 5, "The insertion of 49 bases is now structural"
    assert status()["attempt_id"] != first
    return {"initial_attempt": first, "changed_attempt": status()["attempt_id"]}


def setup(work, image):
    for name in ("workflow.py", "profile.toml", "genome.fa", "genome.fa.fai", "regions.bed", "edge.bed", "nothing.bed", "outside.bed",
                 *(f"{callset}.vcf.gz{suffix}" for callset in ("truth", "calls") for suffix in ("", ".tbi"))):
        shutil.copy(ROOT / "example" / name, work)
    package = files("gwflow_ont_score_small")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-score-small"),
        "sif_sha256": sha,
        "image_registry_ref": manifest.get("runtime", {}).get("registry_ref"),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--image", required=True, type=Path, help="Path to the cluster's Apptainer runtime SIF")
    parser.add_argument("--workdir", required=True, type=Path, help="Empty or new scratch directory")
    args = parser.parse_args()
    if not __debug__:
        parser.error("The fixture requires Python assertions enabled")
    if platform.system() != "Linux" or platform.machine() != "x86_64" or sys.version_info[:2] != (3, 12):
        parser.error("Use native x86-64 Linux with Python 3.12")
    image = args.image.resolve(strict=True)
    if not image.is_file():
        parser.error("--image must name a local SIF file")
    if not os.access(GWFLOW, os.X_OK) or not shutil.which("apptainer"):
        parser.error("Install gwflow in the active Python environment and put apptainer on PATH")
    work = args.workdir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        parser.error("--workdir must be empty")
    os.chdir(work)
    evidence = setup(work, image)
    if evidence["image_registry_ref"]:
        os.environ.pop("WORKFLOW_SIF", None)
        cache = work / "image-cache"
        os.environ["GWFLOW_IMAGE_CACHE"] = str(cache)
    else:
        os.environ["WORKFLOW_SIF"] = str(image)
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
            if evidence["image_registry_ref"]:
                cached, = cache.glob("*.sif")
                with cached.open("rb") as stream:
                    evidence["cached_sif_sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
                assert evidence["cached_sif_sha256"] == evidence["sif_sha256"], cached
        finally:
            worker.terminate()
            worker.wait(timeout=30)
    (work / "fixture-evidence.json").write_text(json.dumps(evidence, indent=2) + "\n")
    print(f"Fixture passed. Results and logs are in {work}")


if __name__ == "__main__":
    main()
