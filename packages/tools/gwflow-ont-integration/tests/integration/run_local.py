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
TASK = "integration__S1.A3"


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    row, = json.loads(gwflow("status", TASK, "--json").stdout)["tasks"]
    return row


def read(results):
    """What the reader sees of each record: its tier, whether it is on one copy or more, and why it did not pass."""
    records = {}
    with gzip.open(results / "integrated.vcf.gz", "rt") as lines:
        for line in lines:
            if not line.startswith("#"):
                fields = line.rstrip("\n").split("\t")
                info = dict(item.partition("=")[::2] for item in fields[7].split(";"))
                records[f"{fields[0]}:{fields[1]}", info["CLASS"]] = fields[6], fields[9].split(":")[0], info["ZYGOSITY"], info.get("WHY_CHECK"), info["CONFIRM"]
    return records


def exercise(work):
    results = work / "results/S1/A3/integration"

    def run():
        gwflow("run", TASK)
        gwflow("wait", TASK, "--interval", "1", "--timeout", "600")
        row = status()
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        return row["attempt_id"], read(results)

    first, records = run()
    new, check = "not_validated", "not_validated,check"
    assert records == {
        ("chr1:1000", "small"): ("PASS", "0|1", "heterozygous", None, new),
        ("chr1:1500", "small"): ("PASS", "1|0", "heterozygous", None, new),
        ("chr1:2000", "small"): ("check", "0/1", "heterozygous", "one_error_mode", check),
        ("chr1:3000", "small"): ("MOSAIC;check", "0/1", "mosaic", "mosaic", check),
        ("chr1:5000", "small"): ("check", "0/1", "heterozygous", "conflict", check),
        # A deletion as the reads show it, and as the read depth does, with a variant on the other copy
        ("chr1:9000", "structural"): ("PASS", "0/1", "heterozygous", None, new),
        ("chr1:9100", "copy_number"): ("PASS", "./.", "unknown", None, new),
        ("chr1:11000", "small"): ("PASS", "1/1", "hemizygous", None, new),
        # Only a module found this inversion.
        ("chr1:20000", "structural"): ("check", "./.", "unknown", "module_only", check),
        # Modules decide in these two places, and the third one cannot be judged in any sample.
        ("chr1:31000", "small"): ("check", "0/1", "heterozygous", "module", check),
        ("chr1:40010", "small"): ("check", "0/1", "heterozygous", "module", check),
        ("chr1:52000", "small"): ("check", "0/1", "heterozygous", "never_assessed", check),
        # A man has two copies of the first part of chrX, and one of the rest.
        ("chrX:5000", "small"): ("PASS", "0/1", "heterozygous", None, new),
        ("chrX:12000", "small"): ("PASS", "1", "hemizygous", None, new),
        ("chrX:13000", "small"): ("check", "0/1", "contradiction", "copies", check),
        ("chrM:3243", "small"): ("check", "./.", "mitochondrial", "module_only", check),
    }, records
    with (results / "genes.tsv").open(newline="") as rows:
        genes = {row["gene_name"]: row for row in csv.DictReader(rows, delimiter="\t")}
    assert {name: (row["small"], row["small_reasons"], row["structural"], row["copy_number"]) for name, row in genes.items()} == {
        "GENE1": ("partly", "conflict,low_quality", "yes", "yes"), "GENE2": ("yes", ".", "yes", "yes"), "CYP21A2": ("no", "module_not_assessed", "yes", "yes"),
        "HTT": ("yes", ".", "yes", "yes"), "SMN1": ("no", "never_assessed", "no", "no"), "GENE3": ("yes", ".", "yes", "yes"), "MT-TL1": ("yes", ".", "yes", "no")}, genes
    assert json.loads((results / "versions.json").read_text())["htslib"] == "1.25"

    gwflow("clean", TASK, "--delete")
    assert status()["next_action"] == "reuse"
    assert run() == (first, records)
    profile = work / "profile.toml"
    text = profile.read_text()
    assert 'tiers = ["check"]' in text
    profile.write_text(text.replace('tiers = ["check"]', 'why_check = ["conflict"]'))
    assert status()["next_action"] == "run"
    second, records = run()
    assert first != second and [place for (place, _), record in records.items() if record[-1] == check] == ["chr1:5000"], records
    return {"initial_attempt": first, "changed_attempt": second}


def setup(work, image):
    shutil.copytree(ROOT / "example", work, dirs_exist_ok=True)
    package = files("gwflow_ont_integration")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-integration"),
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
