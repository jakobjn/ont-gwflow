"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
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
MODULES = "modules__S1.A3"
# The package that has the image of each child
IMAGES = {child: child for child in ("mitoscope", "homozygosity", "unassessed")}


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    return {row["name"]: row for row in json.loads(gwflow("status", "--json").stdout)["tasks"]}


def attempts():
    """The attempt of every Task, all of which must be finished."""
    rows = status()
    assert all(row["next_action"] == "reuse" and row["attempt_id"] for row in rows.values()), rows
    return {name: row["attempt_id"] for name, row in rows.items()}


def retained(work):
    return sorted(path.relative_to(work) for path in (work / "results").rglob("*") if path.is_file())


def exercise(work):
    def run():
        gwflow("run")
        gwflow("wait", "--interval", "1", "--timeout", "600")
        results = work / "results/S1/A3/modules"
        documents = [json.loads(path.read_text()) for path in (*results.glob("*/result.json"), *results.glob("unassessed/*.json")) if path.name != "versions.json"]
        return attempts(), {document["module"]: {locus["name"]: locus["state"] for locus in document["loci"]} for document in documents}

    first, states = run()
    assert first.keys() == {MODULES} | {f"{MODULES}/{child}" for child in IMAGES}
    # The example has no files for these modules.
    without_files = {"locityper": ["panel"], "parakit": ["known_variants", "fusions"], "repeats": ["repeats"], "severus": ["inversions", "translocations", "complex"],
                     "modkit": ["imprinted_regions"]}
    never = {name: dict.fromkeys(loci, "not_assessed") for name, loci in (without_files | {"never_assessed": ["SMN1_SMN2", "PMS2", "GBA1"]}).items()}
    homozygosity = {"homozygosity": {"chr1": "finding", "chr2": "no_finding"}}
    assert states == never | homozygosity | {"mitoscope": {"small_variants": "finding", "large_deletions": "no_finding", "origin": "not_assessed"}}, states
    results = retained(work)
    gwflow("clean", "--delete")
    assert retained(work) == results, "A clean-up removed results of a child, because the composite does not retain them"
    assert run() == (first, states)

    # Without a module, the others keep their results, and somebody else writes its document.
    profile = work / "profile.toml"
    text = profile.read_text()
    assert "with_mitoscope = true" in text
    profile.write_text(text.replace("with_mitoscope = true", "with_mitoscope = false"))
    actions = {name: row["next_action"] for name, row in status().items()}
    assert actions == {MODULES: "run", f"{MODULES}/unassessed": "run", f"{MODULES}/homozygosity": "reuse"}, actions
    second, states = run()
    assert states == never | homozygosity | {"mitoscope": dict.fromkeys(["small_variants", "large_deletions", "origin"], "not_assessed")}, states
    return {"initial_attempts": first, "changed_attempts": second}


def setup(work):
    shutil.copytree(ROOT / "example", work, dirs_exist_ok=True)
    package = files("gwflow_ont_targeted_modules")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    images = {child: subprocess.run([ROOT.parents[2] / "dev", "image", f"gwflow-ont-{name}"], text=True, check=True,
                                    stdout=subprocess.PIPE).stdout.strip() for child, name in IMAGES.items()}
    with (work / "profile.toml").open("a") as profile:
        profile.write("\n[images]\n" + "".join(f'{child} = "{image}"\n' for child, image in images.items()))
    # The k-mers of the reference take 5 MB, so the example does not have them.
    subprocess.run(["apptainer", "--quiet", "exec", "--containall", "--bind", f"{work}:/mnt", "--pwd", "/mnt", images["mitoscope"], "micromamba", "run", "-p", "/opt/conda/envs/runtime",
                    "kmc", "-k29", "-ci1", "-fm", "-t2", "-m2", "MT.fasta", "MT", "."], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-ont-targeted-modules"),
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
