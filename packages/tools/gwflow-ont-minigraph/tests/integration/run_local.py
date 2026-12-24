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
TASKS = "index__tiny", "align__S1.A2", "project__S1.A2"


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    rows = {row["name"]: row for row in json.loads(gwflow("status", "--json").stdout)["tasks"]}
    assert rows.keys() == set(TASKS), rows
    return [rows[task] for task in TASKS]


def actions():
    return [row["next_action"] for row in status()]


def change(work, before, after):
    profile = work / "profile.toml"
    text = profile.read_text()
    assert before in text
    profile.write_text(text.replace(before, after))


def exercise(work):
    results = work / "results"

    def read(path):
        return json.loads((results / path).read_text())

    def run():
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        assert (results / "index/graph.contigs.tsv").read_text() == "chr1\t12000\nchr2\t5000\n"
        paths = [line.split("\t")[5] for line in gzip.decompress((results / "align/graph.gaf.gz").read_bytes()).decode().splitlines()]
        assert paths == [">s1", ">s1>s6>s2", ">s5"]
        metrics = read("align/metrics.json")
        assert metrics["reads"] == metrics["aligned_reads"] == 3 and metrics["bases"] == 6600
        assert read("project/projection.json")["projected"] == 3
        assert (results / "project/alignment.bam.bai").read_bytes().startswith(b"BAI\1")
        records = gzip.decompress((results / "project/alignment.bam").read_bytes())
        assert records.count(b"RGZ") == records.count(b"MMZ") == 3 and records.count(b"\tSM:S1") == 2
        assert read("index/versions.json").keys() == {"python", "vg"}
        assert read("align/versions.json")["minigraph"] == "0.21-r606"
        versions = read("project/versions.json")
        assert (versions["samtools"], versions["vg"]) == ("1.25", "1.79.0")
        assert actions() == ["reuse"] * 3, status()
        return [row["attempt_id"] for row in status()]

    first = run()
    gwflow("clean", "--delete")
    assert actions() == ["reuse"] * 3
    assert run() == first
    change(work, 'memory = "1g"', 'memory = "900m"')
    assert actions() == ["reuse"] * 3
    # The last table of the profile holds the resources of the projection, which nothing else depends on.
    change(work, "[resources.project]\ncores = 2", "[resources.project]\ncores = 1")
    assert actions() == ["reuse", "reuse", "run"]
    second = run()
    assert first[:2] == second[:2] and first[2] != second[2]
    return {"initial_attempts": first, "changed_attempts": second}


def setup(work, image):
    for name in ("workflow.py", "profile.toml", "graph.gfa", "genome.fa.fai", "reads_1.bam", "reads_2.bam"):
        shutil.copy(ROOT / "example" / name, work)
    package = files("gwflow_ont_minigraph")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-minigraph"),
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
