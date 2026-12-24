"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
import gzip
import hashlib
import json
import os
import platform
import shutil
import struct
import subprocess
import sys
import time
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path

from gwf.backends.local import get_socket_path

ROOT = Path(__file__).resolve().parents[2]
GWFLOW = Path(sys.prefix, "bin", "gwflow")
TASKS = "index__example", "align__S1.A3"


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
    def run(kmer, window):
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        results = work / "results/index"
        # The index format starts with its version, the window, the k-mer size, the bucket bits, and the sequence count.
        magic, w, k, _, sequences = struct.unpack("<4s4I", (results / "genome.mmi").read_bytes()[:20])
        assert (magic, w, k, sequences) == (b"MMI\2", window, kmer, 2)
        assert (results / "genome.fa.fai").read_text() == "chr1\t900\t6\t60\t61\nchr2\t600\t927\t60\t61\n"
        header, *contigs = (results / "genome.dict").read_text().splitlines()
        assert header.startswith("@HD") and [line.split("\t")[1:3] for line in contigs] == [
            ["SN:chr1", "LN:900"], ["SN:chr2", "LN:600"]]
        assert str(work) not in "".join(contigs)
        assert (work / "results/align/alignment.bam.bai").read_bytes().startswith(b"BAI\1")
        records = gzip.decompress((work / "results/align/alignment.bam").read_bytes())
        assert records.count(b"RGZ") == 4 and records.count(b"\tSM:S1") >= 2
        for name in ("index", "align"):
            versions = json.loads((work / "results" / name / "versions.json").read_text())
            assert versions["minimap2"].startswith("2.31") and versions["samtools"] == "1.25"
        assert actions() == ["reuse", "reuse"], status()
        return [row["attempt_id"] for row in status()]

    first = run(19, 19)
    gwflow("clean", "--delete")
    assert actions() == ["reuse", "reuse"]
    assert run(19, 19) == first
    change(work, 'memory = "1g"', 'memory = "900m"')
    assert actions() == ["reuse", "reuse"]
    # The last table of the profile holds the resources for alignment.
    change(work, "[resources.align]\ncores = 2", "[resources.align]\ncores = 1")
    assert actions() == ["reuse", "run"]
    change(work, "lr:hq", "map-ont")
    second = run(15, 10)
    assert not set(first) & set(second)
    return {"initial_attempts": first, "changed_attempts": second}


def setup(work, image):
    for name in ("workflow.py", "profile.toml", "genome.fa", "reads_1.bam", "reads_2.bam"):
        shutil.copy(ROOT / "example" / name, work)
    package = files("gwflow_ont_minimap2")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-minimap2"),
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
