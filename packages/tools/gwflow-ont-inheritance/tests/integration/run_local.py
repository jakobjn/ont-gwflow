"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
import csv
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
TASK = "inheritance__S1.A3"


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    row, = json.loads(gwflow("status", TASK, "--json").stdout)["tasks"]
    return row


def read(results):
    """What the result says about each record, and the lines of new_variants.tsv."""
    with gzip.open(results / "origins.vcf.gz", "rt") as lines:
        records = [line.rstrip("\n").split("\t") for line in lines if not line.startswith("#")]
    with (results / "new_variants.tsv").open(newline="") as rows:
        new = {row["id"]: row for row in csv.DictReader(rows, delimiter="\t")}
    return {fields[2]: dict(item.partition("=")[::2] for item in fields[7].split(";")) for fields in records}, new


def exercise(work):
    results = work / "results/S1/A3/family"

    def run():
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        row = status()
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        return row["attempt_id"], read(results)

    first, (records, new) = run()
    assert {name: (says["ORIGIN"], says["MOTHER"], says["FATHER"], says.get("COPY")) for name, says in records.items()} == {
        "v1": ("mother", "some_copies", "absent", "mother"), "v2": ("father", "absent", "some_copies", "father"), "sv1": ("father", "absent", "some_copies", "father"),
        "v3": ("maybe_parent", "reads", "absent", "mother"), "v4": ("new", "absent", "no_copy", "mother")}, records
    # The new variant on the only chrX of a boy comes first, although his father says nothing about it.
    assert [(name, row["mother_reads_with"], row["mother_reads_reference"], row["repeat"]) for name, row in new.items()] == [("v4", "0", "20", "no"), ("v3", "3", "17", "no")], new
    family = json.loads((results / "family.json").read_text())
    check = json.loads((work / "results/families/F1/A3/check/check.json").read_text())
    # Five variants cannot show whether three samples are of one family.
    assert check["outcome"] == "not_checked" and family["state"] == "compared" and "could not check" in family["limitations"][-1], family

    gwflow("clean", TASK, "--delete")
    assert status()["next_action"] == "reuse"
    assert run() == (first, (records, new))
    profile = work / "profile.toml"
    text = profile.read_text()
    assert "long_run = 7" in text
    profile.write_text(text.replace("long_run = 7", "long_run = 1"))
    assert status()["next_action"] == "run"
    second, (_, new) = run()
    # The runs of one base only concern insertions and deletions, so the two single-base variants stay as they are.
    assert first != second and {row["repeat"] for row in new.values()} == {"no"}, new
    return {"initial_attempt": first, "changed_attempt": second}


def setup(work, image):
    shutil.copytree(ROOT / "example", work, dirs_exist_ok=True)
    package = files("gwflow_ont_inheritance")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-inheritance"),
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
