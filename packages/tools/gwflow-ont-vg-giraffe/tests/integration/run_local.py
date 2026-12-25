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
TASKS = "index__example", "giraffe_index__example", "count__S1", "sample__S1", "map__S1"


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


def reads(path):
    """The number of records in a BAM file, each of which has one read group."""
    return gzip.decompress(path.read_bytes()).count(b"RGZ")


def exercise(work):
    def run():
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        assert reads(work / "results/map/alignment.bam") == reads(work / "reads_1.bam") + reads(work / "reads_2.bam") > 0
        assert (work / "results/map/alignment.bam.bai").read_bytes().startswith(b"BAI\1")
        # The aligner refuses other indexes than those of its graph, so it is enough here that they are written.
        assert all((work / "results/giraffe_index" / name).stat().st_size for name in ("graph.dist", "graph.longread.withzip.min", "graph.longread.zipcodes"))
        samples = (work / "results/index/samples.tsv").read_text().splitlines()
        assert sorted(samples) == sorted(f"{sample}\t{contig}" for sample in ("GRCh38", "A", "B", "C") for contig in ("chr1", "chr2")), samples
        versions = {"vg": "1.79.0", "kmc": "3.2.4", "samtools": "1.25"}
        for name, tools in {"index": ["vg"], "giraffe_index": ["vg"], "count": ["kmc", "samtools"], "sample": ["vg"], "map": ["samtools", "vg"]}.items():
            assert json.loads((work / "results" / name / "versions.json").read_text()) == {tool: versions[tool] for tool in tools}
        assert actions() == ["reuse"] * 5, status()
        return [row["attempt_id"] for row in status()]

    first = run()
    gwflow("clean", "--delete")
    assert actions() == ["reuse"] * 5
    assert run() == first
    change(work, 'memory = "1g"', 'memory = "1100m"')
    assert actions() == ["reuse"] * 5
    change(work, "[resources.map]\ncores = 2", "[resources.map]\ncores = 1")
    assert actions() == ["reuse", "reuse", "reuse", "reuse", "run"]
    change(work, "num_haplotypes = 16", "num_haplotypes = 4")
    second = run()
    assert [old == new for old, new in zip(first, second)] == [True, True, True, False, False]
    return {"initial_attempts": first, "changed_attempts": second}


def setup(work, image):
    for name in ("workflow.py", "profile.toml", "graph.gbz", "genome.fa.fai", "reads_1.bam", "reads_2.bam"):
        shutil.copy(ROOT / "example" / name, work)
    package = files("gwflow_ont_vg_giraffe")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-vg-giraffe"),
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
