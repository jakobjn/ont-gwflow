"""The layer rules, checked from the command line on small example repositories."""

import pytest


def test_downward_imports_with_exact_pins_pass(repository):
    repository.add("composites", "gwflow-ont-inner", requires=["gwflow-ont-mapper==0.1.0"],
                   recipe=["gwflow-ont-mapper ==0.1.0 py_0"], source="import gwflow_ont_mapper\n")
    # Gated calls holds the SV and CNV composites, so composites may nest.
    repository.add("composites", "gwflow-ont-outer", requires=["gwflow-ont-inner==0.1.0"],
                   source="from gwflow_ont_inner import inner\n")
    repository.add("pipelines", "gwflow-ont-production",
                   requires=["gwflow-ont-outer==0.1.0", "gwflow-ont-records==0.1.0"],
                   source="import gwflow_ont_outer, gwflow_ont_records\n")
    result = repository.dev("layout")
    assert result.returncode == 0, result.stdout + result.stderr


@pytest.mark.parametrize("layer, imported, message", [
    ("tools", "gwflow_ont_mapper", "tools packages must not use tools packages (gwflow-ont-mapper)"),
    ("types", "gwflow_ont_mapper", "types packages must not use tools packages (gwflow-ont-mapper)"),
    ("types", "gwflow_ont_records", "types packages must not use types packages (gwflow-ont-records)"),
])
def test_import_across_layers_or_tool_packages_is_refused(repository, layer, imported, message):
    package = repository.add(layer, "gwflow-ont-new", source=f"import json\n\ndef late():\n    from {imported}.task import x\n")
    result = repository.dev("layout")
    assert result.returncode == 1
    where = (package / "src/gwflow_ont_new/__init__.py").relative_to(repository.path)
    assert f"{where}:4: {message}" in result.stdout


def test_a_declared_dependency_does_not_excuse_a_crossed_layer(repository):
    repository.add("tools", "gwflow-ont-new", requires=["gwflow-ont-mapper==0.1.0"])
    result = repository.dev("layout")
    assert result.returncode == 1
    assert "gwflow-ont-new/pyproject.toml: tools packages must not use tools packages (gwflow-ont-mapper)" in result.stdout


def test_an_undeclared_import_is_refused(repository):
    repository.add("tools", "gwflow-ont-new", source="import gwflow_ont_records\n")
    result = repository.dev("layout")
    assert result.returncode == 1
    assert "gwflow-ont-records is imported but not declared in pyproject.toml" in result.stdout


@pytest.mark.parametrize("requirement", [
    "gwflow-ont-records", "gwflow-ont-records>=0.1.0", "gwflow-ont-records==0.1.*", "gwflow-ont-records==0.2.0",
    "gwflow_ont_records~=0.1.0",
])
def test_an_internal_dependency_needs_the_exact_version(repository, requirement):
    repository.add("tools", "gwflow-ont-new", requires=[requirement], recipe=["gwflow-ont-records ==0.1.0"])
    result = repository.dev("layout")
    assert result.returncode == 1
    assert "gwflow-ont-new/pyproject.toml: pin gwflow-ont-records==0.1.0" in result.stdout


@pytest.mark.parametrize("recipe", [[], ["gwflow-ont-records"], ["gwflow-ont-records >=0.1.0"]])
def test_the_recipe_repeats_the_pin(repository, recipe):
    repository.add("tools", "gwflow-ont-new", requires=["gwflow-ont-records==0.1.0"], recipe=recipe)
    result = repository.dev("layout")
    assert result.returncode == 1
    assert "gwflow-ont-new/conda-recipe/meta.yaml: pin gwflow-ont-records ==0.1.0" in result.stdout


@pytest.mark.parametrize("stage, accepted", [("B1", True), ("none", True), ("B7", False), ("b3", False), ("", False)])
def test_a_benchmark_stage_that_does_not_exist_is_refused(repository, stage, accepted):
    recipe = repository.path / "packages/tools/gwflow-ont-mapper/conda-recipe/meta.yaml"
    recipe.write_text(f"{recipe.read_text()}\nextra:\n  benchmark-stage: {stage}\n")
    result = repository.dev("layout")
    assert result.returncode == (not accepted), result.stdout
    assert ("gwflow-ont-mapper/conda-recipe/meta.yaml: benchmark-stage must be" in result.stdout) is not accepted


def test_a_lock_with_a_channel_token_is_refused(repository):
    lock = repository.path / "packages/tools/gwflow-ont-mapper/images/runtime/envs/runtime/conda-linux-64.lock"
    lock.parent.mkdir(parents=True)
    url = "https://conda.anaconda.org{}/conda-forge/noarch/tool-1-0.conda#" + "a" * 64
    lock.write_text("@EXPLICIT\n" + url.format("") + "\n")
    assert repository.dev("layout").returncode == 0
    lock.write_text("@EXPLICIT\n" + url.format("/t/secret") + "\n")
    result = repository.dev("layout")
    assert result.returncode == 1
    assert "conda-linux-64.lock:2: expected a public https://conda.anaconda.org URL with a SHA-256" in result.stdout
    assert "secret" not in result.stdout


DEFINITION = f"""\
Bootstrap: docker
From: example/compiler@sha256:{"a" * 64}
Stage: compiler

Bootstrap: docker
From: example/base:1.0@sha256:{"a" * 64}

%files from compiler
    /usr/bin/tool /usr/bin/tool
%files
    # Comments and an apostrophe don't matter.
    envs /opt/envs
%post
    cp /etc/hosts /tmp
"""


@pytest.mark.parametrize("old, new, message", [
    (f"base:1.0@sha256:{'a' * 64}", "base:1.0", "6: pin the base image with its @sha256: digest"),
    ("    envs", "    /opt/reference.fa", "12: the image can only copy files from images/runtime, not /opt/reference.fa"),
    ("    envs", "    ../../src", "12: the image can only copy files from images/runtime, not ../../src"),
])
def test_an_image_input_that_its_fingerprint_would_miss_is_refused(repository, old, new, message):
    definition = repository.path / "packages/tools/gwflow-ont-mapper/images/runtime/Apptainer.def"
    definition.parent.mkdir(parents=True)
    definition.write_text(DEFINITION)
    result = repository.dev("layout")
    assert result.returncode == 0, result.stdout
    definition.write_text(DEFINITION.replace(old, new))
    result = repository.dev("layout")
    assert result.returncode == 1
    assert f"gwflow-ont-mapper/images/runtime/Apptainer.def:{message}" in result.stdout


def test_every_problem_is_reported_and_stops_the_check(repository):
    repository.add("tools", "gwflow-ont-one", source="import gwflow_ont_mapper\n")
    repository.add("tools", "gwflow-ont-two", requires=["gwflow-ont-records"])
    repository.add("extras", "gwflow-ont-three")
    result = repository.dev("check")
    assert result.returncode == 1
    for name in ("gwflow-ont-one", "gwflow-ont-two", "packages/extras"):
        assert name in result.stdout
    assert "passed" not in result.stdout
