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
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path

from gwf.backends.local import get_socket_path
from gwflow_ont_reference_fetch import load_bundle

ROOT = Path(__file__).resolve().parents[2]
REPOSITORY = ROOT.parents[2]
FIXTURE = REPOSITORY / "fixtures/reference"
GWFLOW = Path(sys.prefix, "bin", "gwflow")


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def attempts():
    """The attempt of every Task, all of which must be finished."""
    rows = json.loads(gwflow("status", "--json").stdout)["tasks"]
    assert all(row["next_action"] == "reuse" and row["attempt_id"] for row in rows), rows
    return {row["name"]: row["attempt_id"] for row in rows}


def contents(directory):
    return {path.relative_to(directory).as_posix(): path.read_bytes()
            for path in directory.rglob("*") if path.is_file()}


def exercise(work):
    def run():
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        return attempts()

    first = run()
    expected = contents(FIXTURE)
    # The digest in the name of the index changes with the version of the package that builds it. The fixture has a fixed name.
    index = next((work / "results/indexes").iterdir()).name
    results = {name.replace(index, "tiny_1"): content.replace(index.encode(), b"tiny_1")
               for name, content in contents(work / "results").items()}
    assert results.keys() == expected.keys() - {"README.md", "make_fasta.sh"}, results.keys()
    different = [name for name in results if results[name] != expected[name]]
    assert not different, f"These files differ from {FIXTURE}: {different}"
    subprocess.run([Path(sys.prefix, "bin", "ont-reference"), "verify", work / "results/bundles/tiny_1/bundle.json"],
                   check=True)
    gwflow("clean", "--delete")
    assert run() == first

    # A release with one more file reuses everything else, and leaves the old release as it was.
    path = work / "reference.json"
    definition = json.loads(path.read_text())
    sites = b"chr20\t100000\t100100\n"
    (work / "downloads/sites.bed").write_bytes(sites)
    definition["sources"]["sites"] = {"file": "sites.bed", "checksum": f"sha256:{hashlib.sha256(sites).hexdigest()}",
                                      "version": "1", "license": "CC0", "note": "Made up"}
    path.write_text(json.dumps(definition | {"release": "tiny_2"}))
    second = run()
    added = second.keys() - first.keys()
    assert {name.partition(".")[0] for name in added} == {"fetch__sites", "bundle__tiny_2"}, added
    assert all(second[name] == first[name] for name in first.keys() & second.keys())
    assert len(first.keys() & second.keys()) == 2
    for release in ("tiny_1", "tiny_2"):
        load_bundle(work / f"results/bundles/{release}/bundle.json")
    return {"initial_attempts": first, "changed_attempts": second}


def image(package):
    command = [REPOSITORY / "dev", "image", package]
    return subprocess.run(command, text=True, check=True, stdout=subprocess.PIPE).stdout.strip()


def setup(work):
    shutil.copytree(ROOT / "example", work, dirs_exist_ok=True)
    images = {"fetch": image("gwflow-ont-reference-fetch"), "minimap2": image("gwflow-ont-minimap2")}
    with (work / "site.toml").open("a") as site:
        site.write("[images]\n" + "".join(f"{name} = {json.dumps(path)}\n" for name, path in images.items()))
    package = files("gwflow_ont_reference")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-reference"),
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
