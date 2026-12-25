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
TASK, WITH_GRAPH = "tiers__S1.A3", "resolved__S1.A3"
# The callset of the merge's own example, with two copy-number variants. Each is (chromosome, position, tier, kinds of evidence, what the read depth
# says), worked out by hand.
READS, PHASED, PILEUP, DEPTH, GRAPH = "read_signatures", "phased_consensus", "pileup", "read_depth", "graph_genotyping"
TIERS = [
    ("chr1", 500, "PASS", [PILEUP, PHASED], None),
    ("chr1", 1000, "check", [PILEUP], None),
    ("chr1", 1500, "check", [PHASED], None),
    # A region in conflict
    ("chr1", 2000, "check", [PILEUP, PHASED], None),
    ("chr1", 2040, "check", [PILEUP, PHASED], None),
    ("chr1", 2500, "PASS", [PILEUP, PHASED], None),
    ("chr1", 2501, "PASS", [PILEUP, PHASED], None),
    ("chr1", 5000, "PASS", [PILEUP, PHASED], None),
    ("chr1", 10000, "check", [READS], "too_short"),
    ("chr1", 11001, "PASS", [READS, PILEUP], "too_short"),
    ("chr1", 12001, "PASS", [READS, PHASED], "too_short"),
    # The deletion of 10 kb, first as the read depth shows it
    ("chr1", 13500, "PASS", [DEPTH, READS], None),
    ("chr1", 14000, "PASS", [READS, DEPTH], "changed"),
    # A duplication without more reads
    ("chr1", 24500, "check", [READS], "no_change"),
    ("chr2", 100, "check", [PILEUP], None),
    ("chr2", 500, "check", [DEPTH], None),
    ("chrX", 2000, "PASS", [PILEUP, PHASED], None),
]
UNRESOLVED = [("1000", "one_caller"), ("1500", "one_caller"), ("2000", "conflict"), ("10000", "conflict"), ("24500", "one_error_mode"),
              ("100", "one_caller"), ("500", "one_error_mode")]
# What the graph changes: the tier, the genotype, and the kinds of evidence. The answers are those of gwflow-ont-graph-genotype for its own example.
# DeepVariant's variant at 1000 is there. longcallD's at 1500 is not. In the conflict, longcallD is right: the first variant is on both copies.
CHANGED = {1000: ("PASS", "0/1", [PILEUP, GRAPH]), 2000: ("PASS", "1/1", [PILEUP, PHASED, GRAPH]), 2040: ("PASS", "0/1", [PILEUP, PHASED, GRAPH])}
STILL_UNRESOLVED = [("1500", "other_allele"), ("10000", "similar_call"), ("24500", "no_sequence"), ("100", "no_graph"), ("500", "no_sequence")]


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    row, = json.loads(gwflow("status", TASK, "--json").stdout)["tasks"]
    return row


def exercise(work):
    results = work / "results/S1/A3/tiers"

    def run(expected):
        gwflow("run", TASK)
        gwflow("wait", TASK, "--interval", "1", "--timeout", "600")
        assert [judged(record) for record in lines(results / "backbone.vcf.gz")] == expected, [judged(record) for record in lines(results / "backbone.vcf.gz")]
        assert [(record[1], record[6]) for record in lines(results / "mosaic.vcf.gz")] == [("4000", "MOSAIC;check")]
        for name in ("backbone.vcf.gz.tbi", "mosaic.vcf.gz.tbi", "unresolved.bed.gz.tbi"):
            assert gzip.decompress((results / name).read_bytes()).startswith(b"TBI\1")
        assert json.loads((results / "versions.json").read_text())["htslib"] == "1.25"
        row = status()
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        return row["attempt_id"]

    first = run(TIERS)
    assert [(str(int(line[1]) + 1), line[4]) for line in lines(results / "unresolved.bed.gz")] == UNRESOLVED
    before = {(record[0], int(record[1])): record for record in lines(results / "backbone.vcf.gz")}
    gwflow("run", WITH_GRAPH)
    gwflow("wait", WITH_GRAPH, "--interval", "1", "--timeout", "600")
    after = {(record[0], int(record[1])): record for record in lines(work / "results/S1/A3/resolved/backbone.vcf.gz")}
    changed = {place[1]: (record[6], record[9].split(":")[0], judged(record)[3]) for place, record in after.items() if judged(record) != judged(before[place])}
    assert after.keys() == before.keys() and changed == CHANGED, changed
    listed = [(str(int(line[1]) + 1), line[8]) for line in lines(work / "results/S1/A3/resolved/unresolved.bed.gz")]
    assert listed == STILL_UNRESOLVED, listed
    gwflow("clean", TASK, "--delete")
    assert status()["next_action"] == "reuse"
    assert run(TIERS) == first
    profile = work / "profile.toml"
    profile.write_text(profile.read_text().replace("min_depth_visible_length = 1000", "min_depth_visible_length = 10000"))
    assert status()["next_action"] == "run"
    second = run([(*row[:4], "too_short") if row[1] == 24500 else row for row in TIERS])
    assert first != second
    return {"initial_attempt": first, "changed_attempt": second}


def lines(path):
    return [line.split("\t") for line in gzip.decompress(path.read_bytes()).decode().splitlines() if not line.startswith("#")]


def judged(record):
    fields = dict(field.partition("=")[::2] for field in record[7].split(";"))
    return record[0], int(record[1]), record[6], fields["ERROR_MODES"].split(","), fields.get("DEPTH")


def setup(work, image):
    for path in (ROOT / "example").iterdir():
        shutil.copy(path, work)
    package = files("gwflow_ont_support_tiers")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-support-tiers"),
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
