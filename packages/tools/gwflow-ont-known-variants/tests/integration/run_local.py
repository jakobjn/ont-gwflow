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
TASK = "known_variants__S1.A3"


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    row, = json.loads(gwflow("status", TASK, "--json").stdout)["tasks"]
    return row


def exercise(work):
    results = work / "results/S1/A3/known_variants"

    def run():
        gwflow("run", TASK)
        gwflow("wait", TASK, "--interval", "1", "--timeout", "600")
        row = status()
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        lines = [json.loads(line) for line in gzip.decompress((results / "known_variants.jsonl.gz").read_bytes()).splitlines()]
        return row["attempt_id"], {line["id"]: [(entry["database"], entry["count"], entry["number"]) for entry in line.get("frequencies", ())] + [entry["id"] for entry in line.get("clinvar", ())] for line in lines}

    first, known = run()
    common = [("colorsdb_small_vcf", 300, 2854), ("gnomad_small_vcf", 15_200, 152_000)]
    assert known == {"common": common, "new": ["501"], "deletion": [("gnomad_sv_vcf", 63, 126_092)]}, known
    summary = json.loads((results / "known_variants.json").read_text())
    assert [entry["state"] for entry in summary["unless_stated"]["structural"]] == ["not_used", "not_used", "not_found"], summary
    assert json.loads((results / "versions.json").read_text())["htslib"] == "1.25"
    gwflow("clean", TASK, "--delete")
    assert status()["next_action"] == "reuse"
    assert run() == (first, known)
    profile = work / "profile.toml"
    text = profile.read_text()
    assert "max_distance = 100" in text and "min_overlap = 0.8" in text
    # The ends of the deletion differ by 60 bases.
    profile.write_text(text.replace("max_distance = 100", "max_distance = 50").replace("min_overlap = 0.8", "min_overlap = 0.99"))
    assert status()["next_action"] == "run"
    second, known = run()
    assert first != second and known == {"common": common, "new": ["501"]}, known
    return {"initial_attempt": first, "changed_attempt": second}


def setup(work, image):
    shutil.copytree(ROOT / "example", work, dirs_exist_ok=True)
    package = files("gwflow_ont_known_variants")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-known-variants"),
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
