"""Which callers run, and what the callset says about those that do not."""

import json
from pathlib import Path

import pytest
from gwflow_ont_samples import CNV_CALLSET_SCHEMA, schema_problems
from in_image import alignment

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
PROFILE = (EXAMPLE / "profile.toml").read_text()
WORKFLOW = (EXAMPLE / "workflow.py").read_text()
WITHOUT_SPECTRE = PROFILE.replace("with_spectre = true", "with_spectre = false")
IMAGES = {"coverage": "mosdepth", "spectre": "spectre", "qdnaseq": "qdnaseq", "cnvpytor": "cnvpytor", "merge": "cnv-merge"}
EVIDENCE = "cnv__S1.A3"


def images(paths):
    return "\n[images]\n" + "".join(f'{child} = "{path}"\n' for child, path in paths.items())


@pytest.mark.parametrize("profile, workflow, children", [
    (PROFILE, WORKFLOW, set(IMAGES)),
    (WITHOUT_SPECTRE, WORKFLOW, {"qdnaseq", "cnvpytor", "merge"}),
    (PROFILE, WORKFLOW.replace(', qdnaseq_bins="bins.rda"', ""), {"coverage", "spectre", "cnvpytor", "merge"}),
    (WITHOUT_SPECTRE, WORKFLOW.replace(', par_regions="par.bed"', ""), {"qdnaseq", "merge"}),
], ids=["everything", "without Spectre", "without the bins of QDNAseq", "without the pseudoautosomal regions"])
def test_a_plan_without_a_caller_is_complete(run_directory, profile, workflow, children):
    run = run_directory(EXAMPLE, files={"workflow.py": workflow})
    placeholder = run.placeholder_image()
    run.write("profile.toml", profile + images(dict.fromkeys(IMAGES, placeholder)))
    assert run.plan() == dict.fromkeys({EVIDENCE} | {f"{EVIDENCE}/{child}" for child in children}, "run")
    dependencies = run.dependencies()
    assert dependencies[EVIDENCE] == {f"{EVIDENCE}/{child}" for child in children}
    assert dependencies[f"{EVIDENCE}/merge"] == {f"{EVIDENCE}/{child}" for child in children - {"merge", "coverage"}}


def test_a_sample_without_reads_has_an_empty_callset_with_reasons(run_directory, runtime_image, tmp_path):
    lengths = [("chr3", 1_200_000), ("chrX", 400_000), ("chrY", 150_000)]
    bam, bai = alignment(runtime_image("gwflow-ont-read-qc"), tmp_path, [], lengths)
    karyotype = {"schema_version": 1, "karyotype": "not_confident", "sex_chromosomes": "not_confident", "reason": "The depth is 0.",
                 "autosome_depth": 0, "chromosomes": []}
    profile = PROFILE + images({child: runtime_image(f"gwflow-ont-{name}") for child, name in IMAGES.items()})
    run = run_directory(EXAMPLE, cores=3, memory="3g", files={
        "alignment.bam": bam, "alignment.bam.bai": bai, "karyotype.json": karyotype, "profile.toml": profile})
    run.run()
    run.wait()
    callset = json.loads((run.results / "S1/A3/cnv/merge/cnvs.json").read_text())
    assert schema_problems(callset, CNV_CALLSET_SCHEMA) == []
    assert callset["cnvs"] == callset["not_assessed"] == []
    assert {region["caller"] for region in callset["regions"]} == {"spectre", "qdnaseq", "cnvpytor"}
    assert all(region["reason"] for region in callset["regions"]), callset
