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
TASK = "merge__S1.A3"
VERSIONS = {"aardvark": "1.3.0-conda", "htslib": "1.25"}
# What the callsets of tests/small_callsets.py say together, worked out by hand. Each is
# (chromosome, position, alternative allele or change in length, callers, what the comparison said).
BOTH = "deepvariant,longcalld"
MERGED = [
    ("chr1", 500, "G", BOTH, "agree"),
    ("chr1", 1000, "A", "deepvariant", "one_caller"),
    ("chr1", 1500, "G", "longcalld", "one_caller"),
    # The genotype of the first one differs, so the second one, which both have, is in the conflict too.
    ("chr1", 2000, "C", BOTH, "conflict"),
    ("chr1", 2040, "T", BOTH, "conflict"),
    # longcallD wrote these two as one change of two bases.
    ("chr1", 2500, "T", BOTH, "agree"),
    ("chr1", 2501, "C", BOTH, "agree"),
    ("chr1", 5000, -3, BOTH, "agree"),
    # DeepVariant deletes 49 bases here, and 60 at the next one.
    ("chr1", 10000, -52, "sniffles2", "conflict"),
    ("chr1", 11001, -60, "sniffles2,cutesv,deepvariant", "agree"),
    ("chr1", 12001, -80, "sniffles2,longcalld", "one_callset"),
    ("chr1", 14000, -10000, "sniffles2,svpg", "bypassed"),
    ("chr1", 24500, "<DUP>", "cutesv", "bypassed"),
    ("chr2", 100, "T", "deepvariant", "one_caller"),
    # He has one chrX, so 1/1 and 0/1 are no conflict.
    ("chrX", 2000, "T", BOTH, "agree"),
]


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    row, = json.loads(gwflow("status", TASK, "--json").stdout)["tasks"]
    return row


def exercise(work):
    results = work / "results/S1/A3/merge"

    def run(expected):
        gwflow("run", TASK)
        gwflow("wait", TASK, "--interval", "1", "--timeout", "600")
        merged, mosaic = (records(results / name) for name in ("merged.vcf.gz", "mosaic.vcf.gz"))
        assert [said(record) for record in merged] == expected, [said(record) for record in merged]
        assert [(record[1], record[6]) for record in mosaic] == [("4000", "MOSAIC")]
        rows = gzip.decompress((results / "calls.tsv.gz").read_bytes()).decode().splitlines()
        assert len(rows) == 1 + 12 + 7 + 1 + 1 + 5  # Every record of the five callsets
        for name in ("merged.vcf.gz.tbi", "mosaic.vcf.gz.tbi"):
            assert gzip.decompress((results / name).read_bytes()).startswith(b"TBI\1")
        assert json.loads((results / "versions.json").read_text()) == VERSIONS
        row = status()
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        return row["attempt_id"]

    first = run(MERGED)
    gwflow("clean", TASK, "--delete")
    assert status()["next_action"] == "reuse"
    assert run(MERGED) == first
    profile = work / "profile.toml"
    profile.write_text(profile.read_text().replace("max_compared_length = 10000", "max_compared_length = 60"))
    assert status()["next_action"] == "run"
    changed = {("chr1", 11001): [("chr1", 11001, -60, "deepvariant", "one_caller"), ("chr1", 11001, -60, "sniffles2,cutesv", "bypassed")],
               ("chr1", 12001): [("chr1", 12001, -80, "sniffles2,longcalld", "bypassed")]}
    second = run([call for expected in MERGED for call in changed.get(expected[:2], [expected])])
    assert first != second
    return {"initial_attempt": first, "changed_attempt": second}


def records(path):
    return [line.split("\t") for line in gzip.decompress(path.read_bytes()).decode().splitlines() if not line.startswith("#")]


def said(record):
    fields = dict(field.partition("=")[::2] for field in record[7].split(";"))
    longer = 0 if record[4].startswith("<") else len(record[4]) - len(record[3])
    return record[0], int(record[1]), longer or record[4], fields["CALLERS"], fields["MERGE"]


def setup(work, image):
    for path in (ROOT / "example").iterdir():
        shutil.copy(path, work)
    package = files("gwflow_ont_aardvark")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-aardvark"),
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
