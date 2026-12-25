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
TASK = "sniffles2__S1.A3"
VERSIONS = {"sniffles2": "2.8.1"}
# What Sniffles2 reports of the variants in tests/synthetic_svs.py. It gives the insertion of 400 bases one base more, it describes the
# inversion also as breakends, and it leaves out the translocation.
CALLS = [
    ("chr1", 4000, "DEL", -300, "0/1"), ("chr1", 7500, "INS", 401, "1/1"), ("chr1", 11000, "DUP", 1501, "0/1"),
    ("chr1", 16006, "INV", 1986, "0/1"), ("chr1", 16006, "BND", "A]chr1:18000]", "0/1"), ("chr1", 16007, "BND", "[chr1:17994[G", "0/1"),
    ("chr1", 17993, "BND", "[chr1:16008[T", "0/1"), ("chr1", 18000, "BND", "G]chr1:16006]", "0/1"),
    ("chr2", 2999, "DEL", -120, "0/1"), ("chrX", 5000, "DEL", -150, "1/1"), ("chrY", 4000, "INS", 200, "1/1"),
]


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    row, = json.loads(gwflow("status", TASK, "--json").stdout)["tasks"]
    return row


def records(path):
    """The records of a callset, after a check that its only sample is the sample key."""
    lines = gzip.decompress(path.read_bytes()).decode().splitlines()
    header, = (line for line in lines if line.startswith("#CHROM"))
    assert header.split("\t")[9:] == ["S1"], header
    return [line.split("\t") for line in lines if not line.startswith("#")]


def variant(record):
    """The chromosome, the position, the type, the length, and the genotype. The alternative allele takes the place of a length if there is none."""
    info = dict(field.partition("=")[::2] for field in record[7].split(";"))
    return record[0], int(record[1]), info["SVTYPE"], int(info.get("SVLEN", 0)) or record[4], record[9].split(":")[0]


def exercise(work):
    results = work / "results/S1/A3/sniffles2"

    def run(expected):
        gwflow("run", TASK)
        gwflow("wait", TASK, "--interval", "1", "--timeout", "600")
        assert [variant(record) for record in records(results / "sv.vcf.gz")] == expected
        assert gzip.decompress((results / "sv.vcf.gz.tbi").read_bytes()).startswith(b"TBI\1")
        assert json.loads((results / "versions.json").read_text()) == VERSIONS
        row = status()
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        return row["attempt_id"]

    first = run(CALLS)
    gwflow("clean", TASK, "--delete")
    assert status()["next_action"] == "reuse"
    assert run(CALLS) == first
    profile = work / "profile.toml"
    profile.write_text(profile.read_text().replace("min_sv_length = 50", "min_sv_length = 130"))
    assert status()["next_action"] == "run"
    second = run([call for call in CALLS if call[3] != -120])
    assert first != second
    return {"initial_attempt": first, "changed_attempt": second}


def setup(work, image):
    for name in ("workflow.py", "profile.toml", "genome.fa", "genome.fa.fai", "repeats.bed", "alignment.bam", "alignment.bam.bai"):
        shutil.copy(ROOT / "example" / name, work)
    package = files("gwflow_ont_sniffles2")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-sniffles2"),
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
