"""A release that is built on this machine, checked from the command line on a small example repository.

The repository has the example Task with its real image, and a pipeline that only holds a science profile and the real check of an installation.
"""

import fcntl
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import pytest
from conftest import ROOT, Repository
from gwflow_ont_reference_bundle import schema_problems
from gwflow_ont_release_manifest import RELEASE_SCHEMA
from run_directory import temporary_directory

BUNDLE = ROOT / "fixtures/reference/bundles/tiny_1/bundle.json"
TOOL, PIPELINE = "gwflow-ont-line-count", "gwflow-ont-production"
IMAGE_LOCK = "images/runtime/envs/runtime/conda-linux-64.lock"
COMPILER_LOCK = "images/runtime/compiler/conda-linux-64.lock"
PROFILE = "version = 3\n\n[intake.provisional]\nmin_read_quality = 9.0\n\n[cnv]\nwith_spectre = false\n"


def example(path):
    """A committed repository that can be released."""
    repository = Repository(path)
    shutil.copy(ROOT / "conda-linux-64.lock", path)
    tool = shutil.copytree(ROOT / "packages/tools" / TOOL, path / "packages/tools" / TOOL, ignore=shutil.ignore_patterns("__pycache__"))
    recipe = tool / "conda-recipe/meta.yaml"
    recipe.write_text(recipe.read_text().replace("benchmark-stage: none", f"benchmark-stage: B3\n  tool-versions: echo \"bash ${{BASH_VERSINFO[0]}}\""))
    # An earlier build stage can need packages that are not in the finished image.
    (tool / COMPILER_LOCK).parent.mkdir()
    (tool / COMPILER_LOCK).write_text(f"@EXPLICIT\nhttps://conda.anaconda.org/conda-forge/linux-64/rust-1.90.0-0.conda#{'0' * 64}\n")
    pipeline = repository.add("pipelines", PIPELINE, requires=[f"{TOOL}==0.1.0"])
    for name in ("LICENSE", "README.md"):
        shutil.copy(tool / name, pipeline)
    requirements = recipe.read_text().partition("\ntest:")[0]
    (pipeline / "conda-recipe/meta.yaml").write_text(f"{requirements}    - {TOOL} ==0.1.0 py_0\n")
    project = (tool / "pyproject.toml").read_text().replace(TOOL, PIPELINE).replace("gwflow_ont_line_count", "gwflow_ont_production")
    (pipeline / "pyproject.toml").write_text(project.replace("image-manifest.json", "science-profile.toml").replace(
        '"gwflow>=1.2.0,<2"', f'"gwflow>=1.2.0,<2", "{TOOL}==0.1.0"'))
    (pipeline / "src/gwflow_ont_production/science-profile.toml").write_text(PROFILE)
    shutil.copy(ROOT / "packages/pipelines" / PIPELINE / "src/gwflow_ont_production/installation.py", pipeline / "src/gwflow_ont_production")
    (path / ".gitignore").write_text("__pycache__/\n")
    repository.git("init", "--quiet", "--initial-branch", "main")
    repository.commit()
    return repository


@pytest.mark.parametrize("state", ["changed", "staged", "untracked"])
def test_a_source_with_changes_that_are_not_committed_is_refused(tmp_path, state):
    repository = example(tmp_path / "repository")
    name = "packages/tools/gwflow-ont-line-count/src/gwflow_ont_line_count/task.py"
    if state == "untracked":
        name = "packages/tools/gwflow-ont-line-count/src/gwflow_ont_line_count/new.py"
    with (repository.path / name).open("a") as stream:
        stream.write("# Changed\n")
    if state == "staged":
        repository.git("add", "--all")
    result = repository.dev("release", tmp_path / "release", "--bundle", BUNDLE)
    assert result.returncode != 0
    assert name in result.stderr and "commit" in result.stderr and "Traceback" not in result.stderr
    assert not (tmp_path / "release").exists()


def build(repository, directory):
    """Build a release, and return its manifest."""
    result = repository.dev("release", directory, "--bundle", BUNDLE)
    assert result.returncode == 0, result.stderr
    return json.loads((directory / "release.json").read_text())


@pytest.fixture(scope="module")
def shared(tmp_path_factory, worker_id):
    """Make a directory that all processes of a test session share.

    Its name is a link that appears after `make` succeeded. After a failure, the next process therefore starts again in a new directory, and shows the
    real reason. A link, unlike a new name, also suits a Conda environment, whose files hold their own path.
    """
    base = tmp_path_factory.getbasetemp()

    def shared(name, make):
        link = (base if worker_id == "master" else base.parent) / name
        with link.with_suffix(".lock").open("w") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if not link.exists():
                directory = Path(tempfile.mkdtemp(prefix=f"{name}-", dir=link.parent))
                make(directory)
                link.symlink_to(directory)
        return link.resolve()
    return shared


@pytest.fixture(scope="module")
def released(shared):
    """The example repository and the directory of its release. A build takes most of a minute."""
    path = shared("released", lambda path: build(example(path / "repository"), path / "release"))
    return Repository.at(path / "repository"), path / "release"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def locked(lock):
    """The SHA-256 of every package in a lock, by file name."""
    return dict(re.findall(r"/([^/]+)#([0-9a-f]{64})$", lock.read_text(), re.M))


def test_the_manifest_records_what_was_built(released):
    repository, directory = released
    manifest = json.loads((directory / "release.json").read_text())
    assert manifest["schema_version"] == 1
    assert manifest["release"] == {"pipeline": "0.1.0", "science_profile": 3, "reference_bundle": "tiny_1"}
    assert manifest["source"] == {"commit": repository.git("rev-parse", "HEAD")}
    assert "acceptance" not in manifest
    assert schema_problems(manifest, RELEASE_SCHEMA) == []

    lock = repository.path / "conda-linux-64.lock"
    python = re.search(r"/python-([0-9.]+)-", lock.read_text())[1]
    assert manifest["engine"]["python"] == python
    assert re.fullmatch(r"[0-9.]+", manifest["engine"]["apptainer"])
    for name, version in (("gwflow", "1.2.0"), ("gwf", "3.0.0")):
        engine = manifest["engine"][name]
        assert engine["version"] == version
        assert locked(lock)[engine["conda_package"]] == engine["conda_sha256"], "The digest is that of the files in the locked package"
        assert re.fullmatch("[0-9a-f]{64}", engine["code_sha256"])
    environment = manifest["environment"]
    assert environment["lock_sha256"] == sha256(lock)
    assert {package["sha256"] for package in environment["packages"].values()} == set(locked(lock).values())

    assert manifest["packages"].keys() == {TOOL, PIPELINE}
    for name, package in manifest["packages"].items():
        assert package["conda_sha256"] == sha256(directory / f"channel/noarch/{name}-0.1.0-py_0.conda")
    assert manifest["packages"][PIPELINE]["requires"] == {TOOL: "==0.1.0 py_0"}
    assert manifest["packages"][TOOL]["benchmark_stage"] == "B3"
    assert "benchmark_stage" not in manifest["packages"][PIPELINE]
    assert manifest["packages"][TOOL]["requires"] == {}

    context = repository.path / "packages/tools" / TOOL / "images/runtime"
    image, = manifest["images"].values()
    assert image["sif_sha256"] == sha256(directory / f"images/{TOOL}.sif")
    assert image["fingerprint"] == next(row["image"] for row in json.loads(repository.dev("affected").stdout) if row["package"] == TOOL)
    base, = image["bases"]
    assert base in (context / "Apptainer.def").read_text() and "@sha256:" in base
    image_lock = context.parents[1] / IMAGE_LOCK
    assert image["locks"] == {"envs/runtime/conda-linux-64.lock": sha256(image_lock), "compiler/conda-linux-64.lock": sha256(context.parents[1] / COMPILER_LOCK)}
    assert image["tools"] == {"python": re.search(r"/python-([0-9.]+)-", image_lock.read_text())[1], "bash": "5"}

    profile = manifest["profiles"]["science-profile"]
    assert profile["sha256"] == hashlib.sha256(PROFILE.encode()).hexdigest()
    assert profile["values"] == {"intake.min_read_quality": {"value": 9.0, "provisional": True}, "cnv.with_spectre": {"value": False, "provisional": False}}

    bundle = manifest["reference_bundle"]
    assert bundle["release"] == "tiny_1"
    assert bundle["files"]["fasta"] == {"sha256": "04262e0b3e37dc1fb1300ed5bd170367e8e9a6a30b9bc6df9a79c4a3f99b5625",
                                        "version": "GRCh38-GIABv3, chr20:100001-200000 and chrM"}
    assert bundle["files"]["minimap2_index"]["version"] == "minimap2 2.31-r1302"
    assert bundle["basecall_models"][0]["caller_models"] == {"deepvariant": "ONT_R104"}


def test_the_manifest_names_no_person_and_no_place(released):
    text = (released[1] / "release.json").read_text()
    for private in (str(Path.home()), Path.home().name, "/tmp", "file:", "http", "/t/"):
        assert private not in text, private


def edit_definition(context):
    with (context / "Apptainer.def").open("a") as stream:
        stream.write("    true\n")


def edit_lock(context):
    lock = context.parents[1] / IMAGE_LOCK
    lock.write_text(lock.read_text().replace("# platform", "#  platform"))


@pytest.mark.parametrize("difference, reason", [("definition", "another definition"), ("lock", "other files"), ("packages", "other packages")])
def test_an_image_that_does_not_match_its_source_is_refused(tmp_path, monkeypatch, runtime_image, difference, reason):
    repository = example(tmp_path / "repository")
    if difference == "packages":
        # A stand-in shows an image in which another build of Python was installed.
        python, = [digest for name, digest in locked(repository.path / "packages/tools" / TOOL / IMAGE_LOCK).items() if name.startswith("python-3")]
        program = tmp_path / "bin/apptainer"
        program.parent.mkdir()
        program.write_text(f'#!/bin/sh\n{shutil.which("apptainer")} "$@" | sed s/{python}/{"0" * 64}/\n')
        program.chmod(0o755)
        monkeypatch.setenv("PATH", f"{program.parent}:{os.environ['PATH']}")
    else:
        {"definition": edit_definition, "lock": edit_lock}[difference](repository.path / "packages/tools" / TOOL / "images/runtime")
        repository.commit()
    fingerprint = next(row["image"] for row in json.loads(repository.dev("affected").stdout) if row["package"] == TOOL)
    # The image cache has the image of the original source under the name of the new one.
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "cache"))
    image = tmp_path / f"cache/ont-gwflow/images/{fingerprint}.sif"
    image.parent.mkdir(parents=True)
    image.symlink_to(runtime_image(TOOL))
    result = repository.dev("release", tmp_path / "release", "--bundle", BUNDLE)
    assert result.returncode != 0
    assert TOOL in result.stderr and reason in result.stderr and "Traceback" not in result.stderr
    assert not (tmp_path / "release").exists()


def test_a_bundle_that_does_not_match_its_manifest_is_refused(tmp_path):
    repository = example(tmp_path / "repository")
    references = shutil.copytree(BUNDLE.parents[2], tmp_path / "reference")
    with (references / "indexes/tiny_1/genome.dict").open("a") as stream:
        stream.write("\n")
    result = repository.dev("release", tmp_path / "release", "--bundle", references / "bundles/tiny_1/bundle.json")
    assert result.returncode != 0
    assert "the file dict does not have the checksum" in result.stderr
    assert not (tmp_path / "release").exists()


def test_a_second_build_of_the_same_source_gives_the_same_manifest(released, tmp_path, monkeypatch):
    """The second release is on another file system than the temporary files, and needs no network."""
    repository, first = released
    monkeypatch.setenv("https_proxy", "http://127.0.0.1:9")  # Nothing answers there.
    # Whenever conda deletes a directory, it makes `.empty` where it was started, and removes it. Two that start in the same place then disturb each other.
    monkeypatch.chdir(tmp_path)
    (tmp_path / ".empty").mkdir()
    with temporary_directory() as directory:
        second = build(repository, directory / "release")
        comparison = repository.dev("compare", first / "release.json", directory / "release/release.json")
    assert (tmp_path / ".empty").exists(), "Conda worked in the directory of the caller"
    assert list(second) == sorted(second)
    assert comparison.stdout.splitlines()[-2:] == [f"Built again from the same source: {TOOL}, {PIPELINE}", "The releases have the same content."]
    for name in second["packages"]:
        # Conda writes the time and the directory of a build into the package. The README of the repository says so.
        second["packages"][name]["conda_sha256"] = sha256(first / f"channel/noarch/{name}-0.1.0-py_0.conda")
    assert second == json.loads((first / "release.json").read_text())


def test_a_rebuilt_environment_plans_no_new_work(released, tmp_path, run_directory, monkeypatch):
    repository, release = released
    monkeypatch.chdir(tmp_path)
    for name in ("first", "second"):
        result = repository.dev("rebuild", os.path.relpath(release), name)
        assert result.returncode == 0, result.stderr
    run = run_directory(repository.path / "packages/tools" / TOOL / "example", env={"WORKFLOW_SIF": release / f"images/{TOOL}.sif"})

    def use(name):
        run.env["PATH"] = f"{tmp_path / name / 'bin'}:{os.environ['PATH']}"
        found = run.command("python", "-c", "import sys, gwflow_ont_line_count as package; print(sys.prefix, package.__file__)").stdout
        assert found.count(str(tmp_path / name)) == 2

    use("first")
    run.run()
    run.wait()
    before = run.submissions()
    use("second")
    assert set(run.plan().values()) == {"reuse"}
    run.run()
    assert run.submissions() == before

    # What a package puts into a command decides. Write a new file, because the old one has a link in the other environment.
    module, = tmp_path.glob("second/lib/python3.12/site-packages/gwflow_ont_line_count/task.py")
    text = module.read_text()
    module.unlink()
    module.write_text(text.replace("sys.argv[1]", "sys.argv[ 1]"))
    assert set(run.plan().values()) == {"run"}


def test_a_changed_package_is_not_installed(released, tmp_path):
    repository, release = released
    copy = shutil.copytree(release, tmp_path / "release", ignore=shutil.ignore_patterns("images"))
    package = copy / f"channel/noarch/{TOOL}-0.1.0-py_0.conda"
    package.write_bytes(package.read_bytes() + b"0")
    result = repository.dev("rebuild", copy, tmp_path / "environment")
    assert result.returncode != 0
    assert TOOL in result.stderr and "Traceback" not in result.stderr
    assert not (tmp_path / "environment").exists()


ENTRY = """
import json
import multiprocessing  # It gives the running command a second name.
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_production.installation import installation_problem

gwf = Workflow()
Path("problem.json").write_text(json.dumps(installation_problem(json.loads(Path("release.json").read_text()))))
"""


@pytest.fixture(scope="module")
def rebuilt(released, shared):
    """An environment that `rebuild` made. The tests share it, so each works on a copy."""
    repository, release = released

    def rebuild(path):
        result = repository.dev("rebuild", release, path / "environment")
        assert result.returncode == 0, result.stderr
    return shared("rebuilt", rebuild) / "environment"


@pytest.fixture
def installation(rebuilt, released, tmp_path):
    """A copy of the rebuilt environment. Call it for the reason why its code is not that of the release, as an entry file of gwflow sees it."""
    prefix = shutil.copytree(rebuilt, tmp_path / "environment", symlinks=True, copy_function=os.link)
    run = tmp_path / "run"
    run.mkdir()
    (run / "workflow.py").write_text(ENTRY)
    shutil.copy(released[1] / "release.json", run)

    # The command `gwflow` in this copy would start the Python of the first environment.
    command = prefix / "bin/copied-gwflow"
    command.write_text("import sys\nfrom gwflow.cli import console_main\nsys.exit(console_main())\n")

    def installation(**variables):
        (run / "problem.json").unlink(missing_ok=True)
        result = subprocess.run([prefix / "bin/python", command, "-b", "local", "status"], cwd=run, text=True, capture_output=True,
                                env={"PATH": os.environ["PATH"], "HOME": str(tmp_path)} | {name: str(value) for name, value in variables.items()})
        assert (run / "problem.json").exists(), result.stderr
        return json.loads((run / "problem.json").read_text())
    installation.prefix, installation.run = prefix, run
    installation.modules = prefix / "lib/python3.12/site-packages"
    return installation


def edit(path):
    """Change a file. Other environments have a link to the same one, so this writes a new file."""
    content = path.read_bytes()
    path.unlink()
    path.write_bytes(content + b"\n")


def other_code(name):
    return f"The code of the package {name} is not the one in the release manifest."


def elsewhere(name):
    return f"The package {name} is not imported from the environment of the release."


def test_a_clean_installation_has_the_code_of_the_release(installation):
    assert installation() is None


@pytest.mark.parametrize("name, package", [
    ("gwflow_ont_line_count/task.py", TOOL), ("gwflow_ont_production/installation.py", PIPELINE),
    ("gwflow/__init__.py", "gwflow"), ("gwf/utils.py", "gwf"),
])
def test_an_edited_file_is_found(installation, name, package):
    edit(installation.modules / name)
    assert installation() == other_code(package)


def test_an_added_file_is_found(installation):
    (installation.modules / "gwflow_ont_line_count/more.py").write_text("")
    assert installation() == other_code(TOOL)


def test_an_edited_science_profile_is_found(installation):
    edit(installation.modules / "gwflow_ont_production/science-profile.toml")
    assert installation() == "The science profile is not the one in the release manifest."


def pip(installation, *args):
    subprocess.run([installation.prefix / "bin/python", "-Im", "pip", "install", "--quiet", "--no-deps", "--no-build-isolation", "--no-index",
                    "--force-reinstall", *args], check=True, capture_output=True, env={"PATH": os.environ["PATH"], "HOME": str(installation.run)})


@pytest.fixture
def development(released, tmp_path):
    """A development copy of the example package, with other code."""
    copy = shutil.copytree(released[0].path / "packages/tools" / TOOL, tmp_path / "development")
    edit(copy / "src/gwflow_ont_line_count/task.py")
    return copy


def test_a_development_copy_over_a_package_is_found(installation, development):
    """This is what `./dev install` does."""
    pip(installation, development)
    assert installation() == other_code(TOOL)


def test_an_editable_installation_is_found_although_its_code_is_the_same(installation, released, tmp_path):
    copy = shutil.copytree(released[0].path / "packages/tools" / TOOL, tmp_path / "same")
    pip(installation, "--editable", copy)
    assert installation() == elsewhere(TOOL)


def test_a_package_from_the_python_path_is_found(installation, development):
    assert installation(PYTHONPATH=development / "src") == elsewhere(TOOL)


def test_a_package_from_the_site_packages_of_the_user_is_found(installation, development, tmp_path):
    shutil.copytree(development / "src", tmp_path / "user/lib/python3.12/site-packages")
    assert installation(PYTHONUSERBASE=tmp_path / "user") == elsewhere(TOOL)
    assert installation(PYTHONUSERBASE=tmp_path / "user", PYTHONNOUSERSITE=1) is None


@pytest.mark.parametrize("place", ["the Python path", "the run directory"])
def test_another_package_from_elsewhere_is_found(installation, tmp_path, place):
    """gwflow imports click. A helper beside the entry file is not a part of the release either."""
    if place == "the Python path":
        shutil.copytree(installation.modules / "click", tmp_path / "other/click")
        assert installation(PYTHONPATH=tmp_path / "other") == elsewhere("click")
    else:
        (installation.run / "helper.py").write_text("")
        (installation.run / "workflow.py").write_text("import helper\n" + ENTRY)
        assert installation() == elsewhere("helper")


def test_a_removed_package_is_found(installation):
    shutil.rmtree(installation.modules / "gwflow_ont_line_count")
    assert installation() == f"The package {TOOL} of the release is not installed."


def test_other_conda_packages_are_found(installation):
    next(installation.prefix.glob("conda-meta/click-*.json")).unlink()
    assert installation() == "The installed packages are not exactly those in the release manifest."
