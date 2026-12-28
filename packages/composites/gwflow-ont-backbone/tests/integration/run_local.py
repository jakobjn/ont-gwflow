"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
import gzip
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
TASK = "backbone__S1.A3"
TOOLS = {"merge": "aardvark", "tiers": "support-tiers", "windows": "graph-genotype", "graph": "graph-genotype", "resolve": "support-tiers",
         "verdict": "quality-gate"}  # The package of each child
# The callsets of tests/small_callsets.py, with two copy-number variants. Each is (chromosome, position, callers, tier without the second look). The
# examples of both tools explain them.
SMALL = "deepvariant,longcalld"
BACKBONE = [
    ("chr1", 500, SMALL, "PASS"), ("chr1", 1000, "deepvariant", "check"), ("chr1", 1500, "longcalld", "check"),
    ("chr1", 2000, SMALL, "check"), ("chr1", 2040, SMALL, "check"), ("chr1", 2500, SMALL, "PASS"), ("chr1", 2501, SMALL, "PASS"), ("chr1", 5000, SMALL, "PASS"),
    ("chr1", 10000, "sniffles2", "check"), ("chr1", 11001, "sniffles2,cutesv,deepvariant", "PASS"), ("chr1", 12001, "sniffles2,longcalld", "PASS"),
    ("chr1", 13500, "qdnaseq", "PASS"), ("chr1", 14000, "sniffles2,svpg", "PASS"), ("chr1", 24500, "cutesv", "check"),
    ("chr2", 100, "deepvariant", "check"), ("chr2", 500, "qdnaseq", "check"), ("chrX", 2000, SMALL, "PASS"),
]
# These pass after the second look: a variant that only DeepVariant has, and a conflict in which longcallD is right, with the genotype of each.
SECOND_LOOK = {1000: "0/1", 2000: "1/1", 2040: "0/1"}


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    return {row["name"]: row for row in json.loads(gwflow("status", "--json").stdout)["tasks"]}


def exercise(work):
    results = work / "results/S1/A3/backbone"

    def callset(child):
        lines = gzip.decompress((results / child / "backbone.vcf.gz").read_bytes()).decode().splitlines()
        return [line.split("\t") for line in lines if not line.startswith("#")]

    def run(expected, passing=SECOND_LOOK):
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        assert [judged(record) for record in callset("tiers")] == expected
        resolved = callset("resolve")
        found = [judged(record) for record in resolved]
        assert found == [(*call[:3], "PASS") if call[0] == "chr1" and call[1] in passing else call for call in expected], found
        genotypes = {int(record[1]): record[9].split(":")[0] for record in resolved if record[0] == "chr1"}
        assert {position: genotypes[position] for position in passing} == passing
        rows = status()
        assert all(row["next_action"] == "reuse" and row["attempt_id"] for row in rows.values()), rows
        return {name: row["attempt_id"] for name, row in rows.items()}

    first = run(BACKBONE)
    assert first.keys() == {"vg_split__example", TASK, *(f"{TASK}/{child}" for child in TOOLS)}
    assert (results / "merge/calls.tsv.gz").is_file()
    # The graph lacks chr2, on which DeepVariant has a call.
    assert verdict(results) == ("flag", {"second_look_regions_above_cap": "pass", "second_look_calls_without_graph": "flag"})
    gwflow("clean", "--delete")
    assert run(BACKBONE) == first

    # Another rule for the tiers does not merge the callsets again.
    profile = work / "profile.toml"
    profile.write_text(profile.read_text().replace('"pileup"', '"phased_consensus"'))
    second = run([(*call[:3], "check") if call[2] == SMALL else call for call in BACKBONE])
    assert {name for name in first if first[name] != second[name]} == {TASK, *(f"{TASK}/{child}" for child in TOOLS if child != "merge")}

    # A cap of one region. The conflict comes first, the other call is not examined, and the sample is flagged.
    profile.write_text(profile.read_text().replace('"phased_consensus"', '"pileup"').replace("max_regions = 100", "max_regions = 1"))
    third = run(BACKBONE, passing={position: genotype for position, genotype in SECOND_LOOK.items() if position != 1000})
    assert verdict(results) == ("flag", {"second_look_regions_above_cap": "flag", "second_look_calls_without_graph": "pass"})
    unresolved = [line.split("\t") for line in gzip.decompress((results / "resolve/unresolved.bed.gz").read_bytes()).decode().splitlines()[1:]]
    assert {line[5]: line[8] for line in unresolved}["v2"] == "above_cap" and {line[9] for line in unresolved} == {"none"}
    return {"initial_attempts": first, "changed_attempts": second, "capped_attempts": third}


def verdict(results):
    document = json.loads((results / "verdict/verdict.json").read_text())
    assert any("No local assembly" in sentence for sentence in document["limitations"])
    return document["outcome"], {check["metric"]: check["outcome"] for check in document["checks"]}


def judged(record):
    fields = dict(field.partition("=")[::2] for field in record[7].split(";"))
    return record[0], int(record[1]), fields["CALLERS"], record[6]


def setup(work):
    shutil.copytree(ROOT / "example", work, dirs_exist_ok=True)
    package = files("gwflow_ont_backbone")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    images = {child: subprocess.run([ROOT.parents[2] / "dev", "image", f"gwflow-ont-{tool}"], text=True, check=True,
                                    stdout=subprocess.PIPE).stdout.strip() for child, tool in TOOLS.items()}
    os.environ["WORKFLOW_IMAGES"] = json.dumps(images)
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-backbone"),
        "images": images,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", required=True, type=Path, help="Empty or new scratch directory")
    args = parser.parse_args()
    if not __debug__:
        parser.error("The fixture requires Python assertions enabled")
    if platform.system() != "Linux" or platform.machine() != "x86_64" or sys.version_info[:2] != (3, 12):
        parser.error("Use native x86-64 Linux with Python 3.12")
    if not os.access(GWFLOW, os.X_OK):
        parser.error("Install gwflow in the active Python environment")
    work = args.workdir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        parser.error("--workdir must be empty")
    os.chdir(work)
    evidence = setup(work)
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
        finally:
            worker.terminate()
            worker.wait(timeout=30)
    (work / "fixture-evidence.json").write_text(json.dumps(evidence, indent=2) + "\n")
    print(f"Fixture passed. Results and logs are in {work}")


if __name__ == "__main__":
    main()
