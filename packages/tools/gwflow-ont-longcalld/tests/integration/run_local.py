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
TASK = "longcalld__S1.A3"
# The planted variants of make_alignment.py, without the SNVs. Each is (chromosome, position, REF bases, ALT bases, genotype).
SMALL = [("chr1", 4500, 50, 1, "het"), ("chr1", 9200, 1, 7, "hom"), ("chr1", 12300, 1, 31, "het")]
STRUCTURAL = [("chr1", 7600, 51, 1, "het"), ("chr1", 10300, 1, 301, "het"), ("chrX", 3000, 81, 1, "hom")]
MOSAIC = [("chr1", 3301, 1, 1, "het"), ("chr1", 5700, 201, 1, "het"), ("chr1", 8300, 1, 36, "het")]
SNVS = {("chr1", start + 1, "het") for start in (*range(1000, 14001, 1000), *range(1500, 14001, 2000))} | {("chrX", 2001, "hom"), ("chrY", 1501, "hom")}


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
    chromosome, position, _, ref, alt = record[:5]
    copies = record[9][:3].count("1")
    return chromosome, int(position), len(ref), len(alt), {1: "het", 2: "hom"}[copies]


def exercise(work):
    def run(small, structural):
        gwflow("run", TASK)
        gwflow("wait", TASK, "--interval", "1", "--timeout", "600")
        results = work / "results/S1/A3/longcalld"
        found = {name: records(results / f"{name}.vcf.gz") for name in ("small", "sv", "mosaic")}
        for name in found:
            assert gzip.decompress((results / f"{name}.vcf.gz.tbi").read_bytes()).startswith(b"TBI\1")
        snvs = [record for record in found["small"] if len(record[3]) == len(record[4])]
        assert len(snvs) == len(SNVS) and {(name, start, copies) for name, start, _, _, copies in map(variant, snvs)} == SNVS
        assert [variant(record) for record in found["small"] if record not in snvs] == small
        assert [variant(record) for record in found["sv"]] == structural
        assert [variant(record) for record in found["mosaic"]] == MOSAIC
        # Nothing in one callset can be taken for a record of another one.
        assert {record[6] for record in found["mosaic"]} == {"MOSAIC"}
        assert {record[6] for record in (*found["small"], *found["sv"])} == {"PASS"}
        assert all("SVTYPE" in record[7] for record in found["sv"])
        assert not any("SVTYPE" in record[7] or "SVLEN" in record[7] for record in found["small"])
        assert ["SOMATIC" in record[7] for name in found for record in found[name]].count(True) == len(MOSAIC)
        assert json.loads((results / "versions.json").read_text()) == {"longcallD": "0.0.12", "bcftools": "1.25"}
        row = status()
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        return row["attempt_id"]

    first = run(SMALL, STRUCTURAL)
    gwflow("clean", TASK, "--delete")
    assert status()["next_action"] == "reuse"
    assert run(SMALL, STRUCTURAL) == first
    profile = work / "profile.toml"
    profile.write_text(profile.read_text().replace("min_sv_length = 50", "min_sv_length = 49"))
    assert status()["next_action"] == "run"
    second = run(SMALL[1:], [SMALL[0], *STRUCTURAL])
    assert first != second
    return {"initial_attempt": first, "changed_attempt": second}


def setup(work, image):
    for name in ("workflow.py", "profile.toml", "genome.fa", "genome.fa.fai", "alignment.bam", "alignment.bam.bai"):
        shutil.copy(ROOT / "example" / name, work)
    package = files("gwflow_ont_longcalld")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-longcalld"),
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
