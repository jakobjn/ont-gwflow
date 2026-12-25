"""Run the commands of a verdict and a gate on constructed metrics, with the Python of the test and without Apptainer."""

import json
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

from gwflow_ont_quality_gate import quality_gate, quality_verdict

LAUNCH = "micromamba run -p /opt/conda/envs/runtime python "
IMAGE = "/local/example.sif"


def verdict_task(rules, documents=1, **options):
    return quality_verdict(**{
        "sample": "S1", "gate": "alignment", "metrics": [f"/results/{number}/metrics.json" for number in range(documents)],
        "rules": rules, "image": IMAGE} | options)


def run(target, work, **options):
    """Run the command of a target with the Python of this test."""
    assert target.spec.count(LAUNCH) > 1, target.spec
    return subprocess.run(["bash", "-ec", target.spec.replace(LAUNCH, f"{shlex.quote(sys.executable)} ")], cwd=work,
                          text=True, capture_output=True, **options)


def judge(rules, *documents, private=False, **options):
    """The completed verdict command, the verdict, and the completed gate command. `private` goes to the gate."""
    with tempfile.TemporaryDirectory() as work:
        for number, metrics in enumerate(documents):
            Path(work, f"metrics_{number}.json").write_text(json.dumps({"schema_version": 1, "metrics": metrics}))
        written = run(verdict_task(rules, len(documents), **options).targets["verdict"], work)
        if written.returncode:
            return written, None, None
        verdict = json.loads(Path(work, "verdict.json").read_text())
        gate = run(quality_gate(verdict="/results/verdict.json", private=private, image=IMAGE).targets["gate"], work)
        assert Path(work, "passed.txt").exists() == (gate.returncode == 0)
        return written, verdict, gate


def metric(name, value, reason=None):
    return {"metric": name, "value": value, "reason": reason}
