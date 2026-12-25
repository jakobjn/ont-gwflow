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
TASK = "deepvariant__S1.A3"


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    row, = json.loads(gwflow("status", TASK, "--json").stdout)["tasks"]
    return row


def genotypes(path):
    """The genotype at every site that has a variant."""
    lines = gzip.decompress(path.read_bytes()).decode().splitlines()
    assert lines[len([line for line in lines if line.startswith("#")]) - 1].endswith("\tFORMAT\tS1"), "The sample has another name"
    records = [line.split("\t") for line in lines if not line.startswith("#")]
    return [(contig, int(position), values.split(":")[0]) for contig, position, *_, passed, _, _, values in records if passed == "PASS"]


def exercise(work):
    # The reads of make_files.py. chrX:500 is in a pseudoautosomal region. At chrX:2500, 24 of 30 reads differ, which is
    # heterozygous for two copies of chrX, but not for the one that this sample has. The 15 at chrX:3500 are too few for one copy.
    expected = [("chr1", 1500, "0/1"), ("chr1", 2500, "1/1"), ("chrX", 500, "0/1"), ("chrX", 2500, "1/1"), ("chrY", 2000, "1/1")]

    def run():
        gwflow("run", TASK)
        gwflow("wait", TASK, "--interval", "1", "--timeout", "1100")
        results = work / "results/S1/A3/deepvariant"
        assert genotypes(results / "calls.vcf.gz") == expected, genotypes(results / "calls.vcf.gz")
        assert genotypes(results / "calls.g.vcf.gz") == expected, genotypes(results / "calls.g.vcf.gz")
        assert json.loads((results / "versions.json").read_text())["deepvariant"] == "1.10.0"
        assert (results / "calls.vcf.gz.tbi").stat().st_size and (results / "calls.g.vcf.gz.tbi").stat().st_size
        row = status()
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        return row["attempt_id"]

    first = run()
    gwflow("clean", TASK, "--delete")
    assert status()["next_action"] == "reuse"
    assert run() == first
    profile = work / "profile.toml"
    profile.write_text(profile.read_text().replace("shards = 3", "shards = 1"))
    assert status()["next_action"] == "run"
    second = run()
    assert first != second
    return {"initial_attempt": first, "changed_attempt": second}


def setup(work, image):
    for name in ("workflow.py", "profile.toml", "genome.fa", "genome.fa.fai", "par.bed", "alignment.bam", "alignment.bam.bai", "karyotype.json"):
        shutil.copy(ROOT / "example" / name, work)
    package = files("gwflow_ont_deepvariant")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-deepvariant"),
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
