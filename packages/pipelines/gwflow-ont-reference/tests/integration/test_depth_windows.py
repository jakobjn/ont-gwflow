"""How a definition asks for the windows in which the depth of a sample is measured. The Task itself is tested in gwflow-ont-reference-fetch."""

import hashlib
import json
from pathlib import Path

import pytest

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
DEFINITION = json.loads((EXAMPLE / "reference.json").read_text())
REGIONS = {"checksum": "md5:" + "0123456789abcdef" * 2, "version": "1", "license": "CC0", "note": "Made up"}
SOURCES = DEFINITION["sources"] | {"chromosomes": REGIONS | {"file": "chromosomes.bed"}, "gaps": REGIONS | {"file": "gaps.bed"}}
SECTION = {"included": ["chromosomes"], "excluded": ["gaps"], "window_size": 1000, "min_window_size": 500}


REGION_FILES = {"downloads/chromosomes.bed": "chr20\t0\t100000\n", "downloads/gaps.bed": "chr20\t50000\t60000\n"}


@pytest.fixture
def example(run_directory):
    """The example with two region files, and a section with changes. A setting of None is left out."""
    def create(sources=SOURCES, images=None, **changes):
        section = {name: value for name, value in (SECTION | changes).items() if value is not None}
        run = run_directory(EXAMPLE, files={"reference.json": DEFINITION | {"sources": sources, "depth_windows": section}} | REGION_FILES)
        images = images or dict.fromkeys(["fetch", "minimap2"], run.placeholder_image())
        with (run.path / "site.toml").open("a") as site:
            site.write("[images]\n" + "".join(f'{name} = "{image}"\n' for name, image in images.items()))
        return run
    return create


def test_a_definition_with_windows_builds_them_from_its_own_sources(example, runtime_image):
    real = {name: SOURCES[name] | {"checksum": "sha256:" + hashlib.sha256(REGION_FILES[f"downloads/{name}.bed"].encode()).hexdigest()}
            for name in ("chromosomes", "gaps")}
    images = {"fetch": runtime_image("gwflow-ont-reference-fetch"), "minimap2": runtime_image("gwflow-ont-minimap2")}
    run = example(SOURCES | real, images, window_size=20000, min_window_size=10000)
    run.run()
    run.wait(timeout=300)

    manifest = run.results / "bundles/tiny_1/bundle.json"
    windows = json.loads(manifest.read_text())["files"]["depth_regions"]
    # 50,000 bases in front of the gap make three windows, and the 40,000 after it two.
    assert (manifest.parent / windows["path"]).read_text().splitlines() == [
        "chr20\t0\t16666", "chr20\t16666\t33333", "chr20\t33333\t50000", "chr20\t60000\t80000", "chr20\t80000\t100000"]
    built_by = windows["built_by"]
    assert built_by["parameters"] == SECTION | {"window_size": 20000, "min_window_size": 10000}
    assert built_by["from"] == ["chromosomes", "gaps", "fai"] and (built_by["tool"], built_by["version"][:5]) == ("python", "3.12.")
    assert "match the manifest" in run.command("ont-reference", "verify", manifest).stdout


def test_another_size_makes_new_windows_and_nothing_else(example):
    run = example()
    first = run.plan()
    run.write("reference.json", DEFINITION | {"release": "tiny_2", "sources": SOURCES, "depth_windows": SECTION | {"window_size": 2000}})
    added = run.plan().keys() - first.keys()
    assert {name.partition(".")[0] for name in added} == {"windows__depth_regions", "bundle__tiny_2"}


@pytest.mark.parametrize("changes, message", [
    ({"included": ["genes"]}, "depth_windows.included: needs the source genes"),
    ({"excluded": ["gaps", "repeats"]}, "depth_windows.excluded: needs the source repeats"),
    ({"excluded": []}, "depth_windows.excluded: needs at least 1"),
    ({"excluded": ["gaps", "chromosomes"]}, "depth_windows: chromosomes cannot be both included and excluded"),
    ({"min_window_size": 600}, "min_window_size at most half of window_size"),
    ({"window_size": None}, "depth_windows: window_size is missing"),
    ({"sources": SOURCES | {"depth_regions": REGIONS | {"file": "windows.bed"}}}, "sources.depth_regions: the pipeline builds this file itself"),
])
def test_a_mistake_with_the_windows_is_reported(example, changes, message):
    status = example(**changes).gwflow("status", check=False)
    assert status.returncode and message in status.stderr
