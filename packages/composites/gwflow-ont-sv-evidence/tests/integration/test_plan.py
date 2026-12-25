"""Which Tasks the composite plans, and what each of them waits for."""

import json
from pathlib import Path

EXAMPLE = Path(__file__).resolve().parents[2] / "example"
EVIDENCE = "sv_evidence__S1.A3"
CALLERS = {f"{EVIDENCE}/{caller}" for caller in ("sniffles2", "cutesv", "svpg")}


def test_the_callers_are_siblings_and_longcalld_is_not_run_again(run_directory):
    run = run_directory(EXAMPLE)
    image = str(run.placeholder_image())
    run.env["WORKFLOW_IMAGES"] = json.dumps(dict.fromkeys(("sniffles2", "cutesv", "svpg", "consensus"), image))
    dependencies = run.dependencies()
    assert dependencies.keys() == {EVIDENCE, f"{EVIDENCE}/consensus", *CALLERS}
    assert not any(dependencies[caller] for caller in CALLERS)
    assert dependencies[f"{EVIDENCE}/consensus"] == CALLERS
