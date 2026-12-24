"""How a definition keeps the benchmark samples out of the files that a benchmark reads."""

import json
from pathlib import Path

import pytest

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
DEFINITION = json.loads((EXAMPLE / "reference.json").read_text())
SOURCE = {"version": "1", "license": "MIT", "note": "Made up"}
GRAPH = SOURCE | {"file": "tiny.gbz", "checksum": "md5:" + "01234567" * 4}
LOO_GRAPH = SOURCE | {"file": "tiny-eval.gbz", "checksum": "md5:" + "76543210" * 4}


@pytest.fixture
def problems(run_directory):
    """What gwflow says about a definition with these leave-one-out sources and samples."""
    def report(sources, samples=None):
        section = {} if samples is None else {"leave_one_out": {"samples": samples}}
        run = run_directory(EXAMPLE, files={"reference.json": DEFINITION | section | {"sources": DEFINITION["sources"] | sources}})
        result = run.gwflow("status", check=False)
        assert result.returncode
        return result.stderr
    return report


@pytest.mark.parametrize("sample, reason", [
    ("HG002", "a benchmark sample of GIAB"),
    ("NA24385", "HG002, a benchmark sample of GIAB"),
    ("GM24385", "HG002, a benchmark sample of GIAB"),
    ("hg002.1", "a benchmark sample of GIAB"),
    ("HG003", "a benchmark sample of GIAB, and the father of HG002"),
    ("NA24695", "HG007, a benchmark sample of GIAB, and the mother of HG005"),
    ("NA12892", "the mother of HG001"),
    ("NA12882", "a child of HG001"),
    ("NA19238", "the mother of NA19240"),
    ("NA18913", "a child of NA19238, the mother of NA19240"),
])
def test_a_benchmark_sample_or_a_relative_is_refused(problems, sample, reason):
    message = problems({"loo_vg_graph": LOO_GRAPH}, ["GRCh38", "HG00097", sample])
    assert f"leave_one_out.samples: {sample} is {reason}" in message
    assert "HG00097" not in message


def test_leave_one_out_files_need_their_samples_and_the_reverse(problems):
    assert "sources.loo_vg_graph: needs the section leave_one_out" in problems({"loo_vg_graph": LOO_GRAPH})
    assert "leave_one_out: needs a source" in problems({"vg_graph": GRAPH}, ["HG00097"])


def test_the_same_file_cannot_serve_production_and_the_benchmark(problems):
    message = problems({"vg_graph": GRAPH, "loo_vg_graph": GRAPH | {"file": "copy.gbz"}}, ["HG00097"])
    assert "sources.loo_vg_graph: is the same file as vg_graph" in message


def test_an_unknown_leave_one_out_name_is_refused(problems):
    """Otherwise nothing would check the samples in the file."""
    assert "sources.loo_graph: the names with loo_ are" in problems({"loo_graph": LOO_GRAPH}, ["HG00097"])
