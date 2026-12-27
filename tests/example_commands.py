"""The commands that the examples of all tool packages would submit. A test can so check a rule for every command here."""

import json
import subprocess
import sys

from run_directory import environment
from workspace import ROOT

# No example has these, so they run after the example of their package, with its variables.
NOT_IN_AN_EXAMPLE = {
    "gwflow-ont-clinical-report": """
clinical_report(review=SignedReview("signed.json", "0" * 64, sample_id="LAB-1", runs=[run]), unsigned="unsigned.json", facts="facts.json",
                results=results, verdicts=verdicts, parameters=ReportParameters(release, acceptance), **settings)
""",
    "gwflow-ont-mosdepth": """
from gwflow_ont_mosdepth import DepthParameters, mosdepth_bins
from gwflow_ont_samples import AlignedSample
mosdepth_bins(alignment=AlignedSample("S1.A3", "a.bam", "a.bam.bai"), bin_size=1000, parameters=DepthParameters(20), image="/local/a.sif")
""",
    "gwflow-ont-sniffles2": """
from gwflow_ont_sniffles2 import Reference, sniffles2_joint
sniffles2_joint(candidates={"S1": "a.snf", "S2": "b.snf"}, reference=Reference("g.fa", "g.fa.fai", "repeats.bed"), image="/local/a.sif")
""",
}
# Prints the template, the job, and the command of each job that an example would submit.
COMMANDS = """
import functools, json, runpy, sys

import gwflow

original, jobs = gwflow.task_template, []


def task_template(function):
    template = original(function)

    @functools.wraps(function)
    def recorded(*args, **options):
        task = template(*args, **options)
        jobs.extend([function.__name__, name, target.spec] for name, target in getattr(task, "targets", {}).items())
        return task
    return recorded


gwflow.task_template = task_template
exec(sys.argv[1], runpy.run_path("workflow.py"))
print(json.dumps(jobs))
"""


def example_commands():
    """The commands of all examples, as [template, job, command]."""
    found = []
    for workflow in sorted(ROOT.glob("packages/tools/*/example/workflow.py")):
        extra = NOT_IN_AN_EXAMPLE.get(workflow.parents[1].name, "")
        result = subprocess.run([sys.executable, "-c", COMMANDS, extra], cwd=workflow.parent, text=True, capture_output=True,
                                env=environment(WORKFLOW_SIF="/local/a.sif", PYTHONDONTWRITEBYTECODE=1))
        assert result.returncode == 0, f"{workflow}\n{result.stderr}"
        found += json.loads(result.stdout)
    return found
