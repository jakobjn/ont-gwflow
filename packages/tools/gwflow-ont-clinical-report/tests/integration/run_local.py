"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path

from gwf.backends.local import get_socket_path

ROOT = Path(__file__).resolve().parents[2]
GWFLOW = Path(sys.prefix, "bin", "gwflow")
REVIEW, REPORT = "review__S1", "report__S1"
MARK = "Not validated for clinical use"


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    return {row["name"]: row for row in json.loads(gwflow("status", "--json").stdout)["tasks"]}


def actions():
    return {name: row["next_action"] for name, row in status().items()}


def sign(work):
    """What two people add to the review record: their decision on two candidates and a finding, with the entries from the table."""
    review = work / "results/S1/review"
    with (review / "candidates.tsv").open(newline="") as lines:
        head, *rows = (line.rstrip("\n").split("\t") for line in lines)
    entries = {row[head.index("id")]: json.loads(row[head.index("entry_for_the_record")]) for row in rows}
    assert set(entries) == {"small_1", "sv_INV_1", "repeats/FXS_FMR1/1"}, entries
    decided = {"decision": "report", "comment": "Fits the referral.", "about_question": True, "name_parents": None}
    record = json.loads((review / "unsigned.json").read_text())
    record |= {"sample_id": "LAB-1", "conclusion": ["The variant in KCNQ2 explains the seizures."], "variants": [entries["small_1"] | decided, entries["sv_INV_1"] | decided],
               "findings": [entries["repeats/FXS_FMR1/1"] | decided],
               "signatures": [{"name": name, "staff_id": staff_id, "signed_on": "2026-12-20", "comment": ""} for name, staff_id in (("Ada Example", "AE1"), ("Bo Sample", "BS2"))]}
    (work / "signed.json").write_text(json.dumps(record))


def exercise(work, image):
    def run():
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        assert set(actions().values()) == {"reuse"}, status()
        return {name: row["attempt_id"] for name, row in status().items()}

    report = work / "results/S1/report/report.html"
    assert actions() == {REVIEW: "run"}, status()
    reviewed = run()
    # The directory as somebody would copy it: without the links that gwflow retains. The session names only files in it.
    copy = work / "copy"
    shutil.copytree(work / "results/S1/review", copy)
    session = ET.parse(copy / "session.xml").getroot()
    named = [session.get("genome"), *(resource.get("path") for resource in session.iter("Resource"))]
    assert named == ["reference.fa.gz", "calls.vcf.gz", "genes.gff3", "reads.bam"] and all((copy / name).is_file() for name in named), named
    reads = subprocess.run(["apptainer", "--quiet", "exec", "--containall", "--bind", f"{copy}:/mnt", "--pwd", "/mnt", image, "micromamba", "run", "-p", "/opt/conda/envs/runtime",
                            "samtools", "view", "--count", "reads.bam", "chr20:10123-10123"], text=True, check=True, stdout=subprocess.PIPE).stdout
    assert int(reads) > 0, reads
    page = (copy / "review.html").read_text()
    assert MARK in page and "This page shows 3 of 3 candidates." in page, page
    # Only the owner and the group can read what the job wrote.
    assert not [path.name for path in (work / "results/S1/review").iterdir() if path.resolve().stat().st_mode & 0o007]
    sign(work)
    assert actions() == {REVIEW: "reuse", REPORT: "run"}, status()
    first = run()
    assert first[REVIEW] == reviewed[REVIEW]
    text = report.read_text()
    assert MARK in text and "Inversion of 10,000 bases" in text and "Units of CGG in FMR1" in text and "Ada Example" in text, text
    assert json.loads(report.with_name("versions.json").read_text())["python"].startswith("3.12.")
    gwflow("clean", "--delete")
    assert run() == first and report.read_text() == text
    profile = work / "profile.toml"
    # Only the acceptance record is commented out, below the other comments.
    before, comment, accepted = profile.read_text().partition("# [acceptance]")
    record, end, rest = (comment + accepted).partition("\n\n")
    profile.write_text(before + record.replace("# ", "") + end + rest)
    assert actions() == {REVIEW: "run", REPORT: "run"}, status()
    second = run()
    # The record still counts, because the pages with and without the mark have the same facts.
    assert first[REPORT] != second[REPORT] and MARK not in report.read_text()
    return {"initial_attempts": first, "changed_attempts": second}


def setup(work, image):
    shutil.copytree(ROOT / "example", work, dirs_exist_ok=True)
    package = files("gwflow_ont_clinical_report")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-clinical-report"),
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
            evidence.update(exercise(work, image))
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
