"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
import gzip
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
TASKS = "phase__S1.A3", "haplotag__S1.A3"


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    rows = {row["name"]: row for row in json.loads(gwflow("status", "--json").stdout)["tasks"]}
    assert rows.keys() == set(TASKS), rows
    return [rows[task] for task in TASKS]


def phased(work):
    """The number of variants with a phase, and why the others have none. Each record has either."""
    with gzip.open(work / "results/S1/A3/phase/phased.vcf.gz", "rt") as lines:
        records = [line.rstrip("\n").split("\t") for line in lines if not line.startswith("#")]
    reasons = {name: field.removeprefix("UNPHASED=") for _, _, name, *_, info, _, _ in records for field in info.split(";") if field.startswith("UNPHASED=")}
    return sum("|" in record[9].split(":")[0] for record in records), reasons


def exercise(work):
    truth = json.loads((work / "truth.json").read_text())

    def run(count, reasons):
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        assert phased(work) == (count, reasons), phased(work)
        for task in ("phase", "haplotag"):
            assert json.loads((work / f"results/S1/A3/{task}/versions.json").read_text())["longphase"] == "2.1.1"
        reads = json.loads((work / "results/S1/A3/haplotag/metrics.json").read_text())["alignments"]
        assert reads["tagged"] > 200 and reads["untagged"] > 50 and not reads["several_blocks"], reads
        assert [row["next_action"] for row in status()] == ["reuse"] * 2, status()
        return [row["attempt_id"] for row in status()]

    count = len(truth["copy"])
    first = run(count, truth["unphased"])
    gwflow("clean", "--delete")
    assert run(count, truth["unphased"]) == first
    profile = work / "profile.toml"
    text = profile.read_text()
    assert 'tiers = ["PASS"]' in text
    profile.write_text(text.replace('tiers = ["PASS"]', 'tiers = ["PASS", "check"]'))
    assert [row["next_action"] for row in status()] == ["run"] * 2, status()
    second = run(count + 1, {name: why for name, why in truth["unphased"].items() if why != "tier"})
    assert not set(first) & set(second)
    return {"initial_attempts": first, "changed_attempts": second}


def setup(work, image):
    for path in (ROOT / "example").iterdir():
        shutil.copy(path, work)
    package = files("gwflow_ont_longphase")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-longphase"),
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
