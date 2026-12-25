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
TASK = "qdnaseq__S1.A3"


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    row, = json.loads(gwflow("status", TASK, "--json").stdout)["tasks"]
    return row


def exercise(work):
    def run():
        gwflow("run", TASK)
        gwflow("wait", TASK, "--interval", "1", "--timeout", "600")
        results = work / "results/S1/A3/qdnaseq"
        found = json.loads((results / "calls.json").read_text())
        # chrX has half the depth, but is not judged.
        regions = [{"chromosome": name, "start": 0, "end": 1_000_000, "expected_copies": 2, "reason": None} for name in ("chr20", "chr21", "chr22")]
        assert found["regions"] == regions, found
        versions = json.loads((results / "versions.json").read_text())
        assert versions["qdnaseq"] == "1.46.0", versions
        row = status()
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        return row["attempt_id"], [(call["chromosome"], call["type"], call["copies"], call["start"], call["end"]) for call in found["calls"]]

    # One of the two copies of 200,000 bases on chr20 is missing, and chr21 has a third copy of 100,000 bases. A bin has 5,000 bases.
    expected = [("chr20", "DEL", 1, 400_000, 600_000), ("chr21", "DUP", 3, 700_000, 800_000)]
    first, calls = run()
    assert [call[:2] for call in calls] == [call[:2] for call in expected], calls
    for (*_, copies, start, end), (*_, true_copies, true_start, true_end) in zip(calls, expected):
        assert abs(copies - true_copies) < 0.25 and abs(start - true_start) <= 10_000 and abs(end - true_end) <= 10_000, calls
    gwflow("clean", TASK, "--delete")
    assert status()["next_action"] == "reuse"
    assert run() == (first, calls)
    profile = work / "profile.toml"
    profile.write_text(profile.read_text().replace("gain_above = 2.5", "gain_above = 3.5"))
    assert status()["next_action"] == "run"
    second, fewer = run()
    assert first != second and fewer == calls[:1], fewer
    return {"initial_attempt": first, "changed_attempt": second}


def setup(work, image):
    for name in ("workflow.py", "profile.toml", "alignment.bam", "alignment.bam.bai", "bins.rda"):
        shutil.copy(ROOT / "example" / name, work)
    package = files("gwflow_ont_qdnaseq")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-qdnaseq"),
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
