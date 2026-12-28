"""The comparison of two release manifests, checked from the command line on small manifests."""

import copy
import json
import re
import subprocess
import sys

import pytest
from conftest import ROOT
from release_manifests import engine
from workspace import packages

ALL = "B1, B2, B3, B4, B5, B6"


def package(code, requires=(), stage=None):
    record = {"version": "0.1.0", "build": "py_0", "conda_sha256": f"conda {code}", "code_sha256": code,
              "requires": {name: "==0.1.0 py_0" for name in requires}}
    return record | ({"benchmark_stage": stage} if stage else {})


def image(name, **tools):
    return {"sif_sha256": f"sif {name}", "fingerprint": f"fingerprint {name}", "bases": ["one@sha256:1", "two@sha256:2"], "apptainer": "1.6.0",
            "locks": {"envs/runtime/conda-linux-64.lock": f"lock {name}"}, "tools": tools}


MANIFEST = {
    "schema_version": 1,
    "release": {"pipeline": "0.1.0", "science_profile": 3, "reference_bundle": "tiny_1"},
    "source": {"commit": "a" * 40},
    "engine": {"gwflow": engine("gwflow", "1.2.0"), "gwf": engine("gwf", "3.0.0"), "python": "3.12.13", "apptainer": "1.6.0"},
    "environment": {"lock_sha256": "lock", "packages": {"click": {"version": "8.1.8", "build": "py_0", "sha256": "click"}}},
    "packages": {
        "gwflow-ont-production": package("production", ["gwflow-ont-aligner", "gwflow-ont-caller", "gwflow-ont-gate", "gwflow-ont-records"], "B6"),
        "gwflow-ont-benchmark": package("benchmark", ["gwflow-ont-aligner", "gwflow-ont-caller"]),
        "gwflow-ont-aligner": package("aligner", stage="B2"),
        "gwflow-ont-caller": package("caller", ["gwflow-ont-records"], "B3"),
        "gwflow-ont-gate": package("gate"),
        "gwflow-ont-records": package("records"),
        "gwflow-ont-example": package("example", stage="none"),
    },
    "images": {"gwflow-ont-aligner": image("aligner", minimap2="2.30", samtools="1.25"), "gwflow-ont-gate": image("gate", python="3.12.13")},
    "profiles": {"science-profile": {"version": 3, "sha256": "profile", "values": {
        "intake.min_read_quality": {"value": 9.0, "provisional": True},
        "alignment_gate.min_read_n50": {"value": 7600, "provisional": True},
        "deepvariant.shards": {"value": 14, "provisional": False},
    }}},
    "reference_bundle": {
        "release": "tiny_1",
        "files": {"fasta": {"sha256": "fasta", "version": "GRCh38"}, "clinvar_vcf": {"sha256": "clinvar", "version": "2026-06"},
                  "loo_vg_graph": {"sha256": "graph", "version": "1"}},
        "basecall_models": [{"basecall": "one", "modified": "one"}, {"basecall": "two", "modified": "two"}],
    },
}


@pytest.fixture
def compare(tmp_path):
    """Compare the manifest with a copy that a function changed, and return the lines of the answer."""
    def run(change, *, old=MANIFEST):
        new = copy.deepcopy(old)
        new = change(new) or new
        for name, manifest in (("old", old), ("new", new)):
            (tmp_path / f"{name}.json").write_text(json.dumps(manifest))
        result = subprocess.run([sys.executable, ROOT / "scripts/dev.py", "compare", tmp_path / "old.json", tmp_path / "new.json"],
                                text=True, capture_output=True)
        assert result.returncode == 0, result.stderr
        return result.stdout.splitlines()
    return run


def put(value, *path):
    """A change that sets one value, or removes it."""
    def change(manifest):
        *parents, last = path
        for key in parents:
            manifest = manifest[key]
        if value is None:
            del manifest[last]
        else:
            manifest[last] = value
    return change


def stages(lines):
    """The stages in the last line."""
    return lines[-1].removeprefix("Benchmark stages to repeat: ")


def line(lines, section, text):
    """The only line of a section with a text."""
    start = lines.index(section)
    rows = [row for row in lines[start + 1:lines.index("", start)] if text in row]
    assert len(rows) == 1, lines
    return rows[0].split()


@pytest.mark.parametrize(("section", "kind", "text", "expected", "change"), [
    # The statement of a package counts more than its users.
    ("Packages", "changed", "gwflow-ont-caller", "B3, B4, B5, B6", put("new", "packages", "gwflow-ont-caller", "code_sha256")),
    # Without a statement, the earliest of its users counts. The gate has one user, and the records have two.
    ("Packages", "changed", "gwflow-ont-gate", "B6", put("new", "packages", "gwflow-ont-gate", "code_sha256")),
    ("Packages", "changed", "gwflow-ont-records", "B3, B4, B5, B6", put("new", "packages", "gwflow-ont-records", "code_sha256")),
    ("Packages", "changed", "gwflow-ont-benchmark", ALL, put("new", "packages", "gwflow-ont-benchmark", "code_sha256")),
    ("Packages", "changed", "gwflow-ont-example", "none", put("new", "packages", "gwflow-ont-example", "code_sha256")),
    ("Packages", "changed", "gwflow-ont-caller", "none", put("0.2.0", "packages", "gwflow-ont-caller", "version")),
    ("Packages", "added", "gwflow-ont-new", "B4, B5, B6", put(package("new", stage="B4"), "packages", "gwflow-ont-new")),
    ("Packages", "added", "gwflow-ont-new", ALL, put(package("new"), "packages", "gwflow-ont-new")),
    ("Packages", "removed", "gwflow-ont-benchmark", ALL, put(None, "packages", "gwflow-ont-benchmark")),
    ("Images", "changed", "gwflow-ont-aligner", "B2, B3, B4, B5, B6", put("new", "images", "gwflow-ont-aligner", "fingerprint")),
    ("Images", "changed", "gwflow-ont-gate", "B6", put(["one@sha256:3"], "images", "gwflow-ont-gate", "bases")),
    ("Images", "added", "gwflow-ont-caller", "B3, B4, B5, B6", put(image("caller", python="3"), "images", "gwflow-ont-caller")),
    ("Images", "removed", "gwflow-ont-gate", "B6", put(None, "images", "gwflow-ont-gate")),
    ("Tools", "changed", "minimap2", "B2, B3, B4, B5, B6", put("2.31", "images", "gwflow-ont-aligner", "tools", "minimap2")),
    ("Tools", "added", "bedtools", "B6", put("2.31", "images", "gwflow-ont-gate", "tools", "bedtools")),
    ("Tools", "removed", "samtools", "B2, B3, B4, B5, B6", put(None, "images", "gwflow-ont-aligner", "tools", "samtools")),
    ("Locks", "changed", "gwflow-ont-gate", "B6", put("new", "images", "gwflow-ont-gate", "locks", "envs/runtime/conda-linux-64.lock")),
    ("Locks", "changed", "conda-linux-64.lock", ALL, put("new", "environment", "lock_sha256")),
    ("Environment", "changed", "click", ALL, put("8.2.0", "environment", "packages", "click", "version")),
    ("Engine", "changed", "python", ALL, put("3.12.14", "engine", "python")),
    # The version of a gwflow with a local fix is the same.
    ("Engine", "changed", "gwflow", ALL, put("new", "engine", "gwflow", "code_sha256")),
    ("Science profile", "changed", "intake.min_read_quality", ALL, put(10.0, "profiles", "science-profile", "values", "intake.min_read_quality", "value")),
    ("Science profile", "changed", "deepvariant.shards", "B3, B4, B5, B6", put(15, "profiles", "science-profile", "values", "deepvariant.shards", "value")),
    ("Science profile", "removed", "alignment_gate.min_read_n50", "B6", put(None, "profiles", "science-profile", "values", "alignment_gate.min_read_n50")),
    # The karyotype decides how DeepVariant calls chrX and chrY, so a part of the gate also changes calls.
    ("Science profile", "added", "alignment_gate.max_copy_deviation", "B3, B4, B5, B6",
     put({"value": 0.2, "provisional": True}, "profiles", "science-profile", "values", "alignment_gate.max_copy_deviation")),
    ("Reference bundle", "added", "depth_regions", "B3, B4, B5, B6", put({"sha256": "new", "version": "1"}, "reference_bundle", "files", "depth_regions")),
    ("Reference bundle", "added", "vg_graph_chr1", "B4, B5, B6", put({"sha256": "new", "version": "1"}, "reference_bundle", "files", "vg_graph_chr1")),
    ("Reference bundle", "added", "loo_vg_graph_chrX", "B4, B5, B6", put({"sha256": "new", "version": "1"}, "reference_bundle", "files", "loo_vg_graph_chrX")),
    # The downsampling measures the depth with the length of the genome.
    ("Reference bundle", "changed", "fasta", ALL, put("new", "reference_bundle", "files", "fasta", "sha256")),
    # A value that was validated is the same value.
    ("Science profile", "changed", "intake.min_read_quality", "none",
     put(False, "profiles", "science-profile", "values", "intake.min_read_quality", "provisional")),
    ("Science profile", "added", "unknown.value", ALL, put({"value": 1, "provisional": True}, "profiles", "science-profile", "values", "unknown.value")),
    ("Reference bundle", "changed", "clinvar_vcf", "B6", put("new", "reference_bundle", "files", "clinvar_vcf", "sha256")),
    ("Reference bundle", "changed", "loo_vg_graph", "B2, B3, B4, B5, B6", put("new", "reference_bundle", "files", "loo_vg_graph", "sha256")),
    ("Reference bundle", "changed", "clinvar_vcf", "none", put("2026-07", "reference_bundle", "files", "clinvar_vcf", "version")),
    ("Reference bundle", "added", "unknown_file", ALL, put({"sha256": "new", "version": "1"}, "reference_bundle", "files", "unknown_file")),
    ("Reference bundle", "removed", "basecall model two", ALL, put([{"basecall": "one", "modified": "one"}], "reference_bundle", "basecall_models")),
    # A part of the manifest that this version does not know.
    ("Unknown", "added", "scheduler", ALL, put("slurm", "scheduler")),
    ("Unknown", "added", "gwflow-ont-gate.license", ALL, put("MIT", "packages", "gwflow-ont-gate", "license")),
])
def test_a_change_names_its_benchmark_stages(compare, section, kind, text, expected, change):
    lines = compare(change)
    row = line(lines, section, text)
    assert row[0] == kind
    first = expected.split(",")[0]
    assert row[-1] == (first if first != "none" else "none")
    assert stages(lines) == expected


def test_the_old_and_the_new_value_are_in_the_answer(compare):
    text = "\n".join(compare(put("2.31", "images", "gwflow-ont-aligner", "tools", "minimap2")))
    assert "2.30 -> 2.31" in text


def test_several_changes_need_every_stage_from_the_earliest(compare):
    def change(manifest):
        manifest["packages"]["gwflow-ont-gate"]["code_sha256"] = "new"
        manifest["packages"]["gwflow-ont-caller"]["code_sha256"] = "new"
    assert stages(compare(change)) == "B3, B4, B5, B6"


def test_a_package_counts_in_both_releases(compare):
    """A caller that becomes a part of the gate still changes the calls."""
    def change(manifest):
        manifest["packages"]["gwflow-ont-caller"] |= {"code_sha256": "new", "benchmark_stage": "B6"}
    assert stages(compare(change)) == "B3, B4, B5, B6"


def test_another_order_is_no_change(compare):
    def reverse(value):
        if isinstance(value, dict):
            return {key: reverse(value[key]) for key in reversed(value)}
        return value[::-1] if isinstance(value, list) else value
    assert compare(reverse)[-1] == "The releases have the same content."


def test_another_build_of_the_same_source_is_no_change(compare):
    def change(manifest):
        manifest["packages"]["gwflow-ont-caller"]["conda_sha256"] = "again"
        manifest["images"]["gwflow-ont-aligner"] |= {"sif_sha256": "again", "apptainer": "1.6.1"}
    lines = compare(change)
    assert "Built again from the same source: gwflow-ont-caller, the image of gwflow-ont-aligner" in lines
    assert lines[-1] == "The releases have the same content."


@pytest.mark.parametrize("change", [put({"outcome": "accepted"}, "acceptance"), put("b" * 40, "source", "commit")])
def test_the_acceptance_and_the_commit_are_not_content(compare, change):
    assert compare(change)[-1] == "The releases have the same content."


UNKNOWN = "No known benchmark stage, so every stage counts: "


@pytest.mark.parametrize("name, change", [
    ("unknown_file", put({"sha256": "new", "version": "1"}, "reference_bundle", "files", "unknown_file")),
    ("unknown.value", put({"value": 1, "provisional": True}, "profiles", "science-profile", "values", "unknown.value")),
    ("gwflow-ont-new", put(package("new"), "packages", "gwflow-ont-new")),
    ("gwflow-ont-new", put(package("new", ["gwflow-ont-example"]), "packages", "gwflow-ont-new")),
    ("gwflow-ont-benchmark", put(image("new", tool="1"), "images", "gwflow-ont-benchmark")),
])
def test_a_part_without_a_known_stage_is_reported(compare, name, change):
    lines = compare(change)
    assert UNKNOWN + name in lines
    assert stages(lines) == ALL


def test_a_package_that_only_unaffected_packages_use_has_no_known_stage(compare):
    """Somebody has to say that a package affects nothing."""
    def change(manifest):
        manifest["packages"]["gwflow-ont-new"] = package("new")
        manifest["packages"]["gwflow-ont-example"]["requires"]["gwflow-ont-new"] = "==0.1.0 py_0"
    lines = compare(change)
    assert UNKNOWN + "gwflow-ont-new" in lines and stages(lines) == ALL


def test_a_package_that_says_none_has_the_stage_of_its_users(compare):
    """A tool that only prepared a reference is used by a caller now."""
    def change(manifest):
        manifest["packages"]["gwflow-ont-example"]["code_sha256"] = "new"
        manifest["packages"]["gwflow-ont-caller"]["requires"]["gwflow-ont-example"] = "==0.1.0 py_0"
    assert stages(compare(change)) == "B3, B4, B5, B6"


def test_a_change_with_a_known_stage_reports_no_other_package(compare):
    assert not any(line.startswith(UNKNOWN) for line in compare(put("new", "packages", "gwflow-ont-caller", "code_sha256")))


@pytest.mark.parametrize("text", ["{", "[]", "{}", '{"schema_version": 2}', '{"schema_version": 1, "packages": {}}'])
def test_a_file_that_is_no_release_manifest_is_refused(tmp_path, text):
    (tmp_path / "good.json").write_text(json.dumps(MANIFEST))
    (tmp_path / "bad.json").write_text(text)
    result = subprocess.run([sys.executable, ROOT / "scripts/dev.py", "compare", tmp_path / "good.json", tmp_path / "bad.json"],
                            text=True, capture_output=True)
    assert result.returncode != 0
    assert "bad.json is not a release manifest" in result.stderr and "Traceback" not in result.stderr


@pytest.mark.parametrize("setting", ["sv.consensus.max_distance", "backbone.merge.min_variant_gap", "backbone.tiers.deepvariant_error_mode"])
def test_error_overlap_needs_the_settings_of_the_later_merge(compare, setting):
    change = put({"value": 1, "provisional": True}, "profiles", "science-profile", "values", setting)
    assert stages(compare(change)) == "B3, B4, B5, B6"


def test_a_changed_review_record_repeats_only_acceptance(compare):
    """The benchmark never reviews its genomes. Use the actual dependencies and stages for the package that owns the record."""
    schema, = ROOT.glob("packages/types/*/src/*/review-record.schema.json")
    owner = schema.parents[2].name
    released = {}
    for here in packages():
        recipe = (here.path / "conda-recipe/meta.yaml").read_text()
        stage = re.search(r"^  benchmark-stage: (\S+)", recipe, re.MULTILINE)
        released[here.name] = package("old", here.requirements, stage[1] if stage else None)
    lines = compare(put("new", "packages", owner, "code_sha256"), old=MANIFEST | {"packages": released, "images": {}})
    assert stages(lines) == "B6"
