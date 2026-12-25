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
        results = work / "results/S1/A3/merge"
        found = json.loads((results / "cnvs.json").read_text())
        records = [line.split("\t") for line in gzip.decompress((results / "cnvs.vcf.gz").read_bytes()).decode().splitlines() if line[0] != "#"]
        assert [record[2] for record in records] == [cnv["id"] for cnv in found["cnvs"]], records
        assert (results / "cnvs.vcf.gz.tbi").stat().st_size
        assert json.loads((results / "versions.json").read_text())["htslib"] == "1.25"
        row = status()
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        return row["attempt_id"], [(cnv["chromosome"], cnv["start"], cnv["end"], cnv["type"], cnv["callers"]) for cnv in found["cnvs"]]

    # QDNAseq found the deletion on chr1 in two parts. On chr2, the shorter call shares 40,000 of its 100,000 bases with the other.
    apart = [("chr1", 990_000, 1_405_000, "DEL", ["qdnaseq", "spectre"]), ("chr2", 500_000, 700_000, "DUP", ["spectre"]),
             ("chr2", 660_000, 760_000, "DUP", ["qdnaseq"]), ("chrX", 2_000_000, 2_050_000, "DEL", ["cnvpytor"])]
    first, cnvs = run()
    assert cnvs == apart, cnvs
    gwflow("clean", TASK, "--delete")
    assert status()["next_action"] == "reuse"
    assert run() == (first, cnvs)
    profile = work / "profile.toml"
    profile.write_text(profile.read_text().replace("min_overlap = 0.5", "min_overlap = 0.4"))
    assert status()["next_action"] == "run"
    second, cnvs = run()
    assert first != second and cnvs == [apart[0], ("chr2", 500_000, 760_000, "DUP", ["qdnaseq", "spectre"]), apart[3]], cnvs
    return {"initial_attempt": first, "changed_attempt": second}


def setup(work, image):
    for name in ("workflow.py", "profile.toml", "spectre.json", "qdnaseq.json", "cnvpytor.json", "genome.fa.fai"):
        shutil.copy(ROOT / "example" / name, work)
    package = files("gwflow_ont_cnv_merge")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-cnv-merge"),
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
