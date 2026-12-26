"""Invented criteria and evidence for the acceptance of a release, and a run of the Task that judges them."""

import json

from workspace import ROOT

PACKAGE = ROOT / "packages/tools/gwflow-ont-acceptance"
EXAMPLE = PACKAGE / "example"
RELEASE = json.loads((EXAMPLE / "release.json").read_text())
MODEL = RELEASE["reference_bundle"]["basecall_models"][0]["basecall"]


def criterion(key, target, *, precision=None, shown_by="confirmed", scores=None):
    """A class of variants, with targets for the sensitivity and maybe for the precision."""
    return {"key": key, "title": f"Class {key}", "sensitivity": {"target": target, "shown_by": shown_by},
            "precision": precision and {"target": precision, "shown_by": shown_by}, "scores": scores}


def confirmed(key, found, missed=0, no_call=0, *, calls=None, **fields):
    """What another method confirmed in patients. `calls` has the numbers of confirmed and refuted calls."""
    return {"class": key, "purpose": "test", "record": f"VAL-{key}", "basecall_model": MODEL, "samples": 12,
            "known_variants": {"found": found, "missed": missed, "no_call": no_call},
            "calls": calls and {"confirmed": calls[0], "refuted": calls[1]}} | fields


def documents(classes, confirmed=(), scores=(), criteria=None, evidence=None):
    """The files of the laboratory. The last two arguments change single fields of them."""
    return {
        "criteria.json": {"schema_version": 1, "name": "CRITERIA-1", "fixed_on": "2027-01-10", "other_basecall_models": "do_not_count",
                          "classes": classes} | (criteria or {}),
        "evidence.json": json.loads((EXAMPLE / "evidence.json").read_text()) | {"scores": list(scores), "confirmed": list(confirmed)} | (evidence or {})}


def start(run_directory, runtime_image, files):
    return run_directory(EXAMPLE, files=files, env={"WORKFLOW_SIF": runtime_image(PACKAGE.name)})


def evaluate(run_directory, runtime_image, files):
    """Run the Task, and return the evaluation."""
    run = start(run_directory, runtime_image, files)
    run.run()
    run.wait()
    return json.loads((run.results / "acceptance/evaluation.json").read_text())


def judged(evaluation):
    return {entry["key"]: entry for entry in evaluation["classes"]}
