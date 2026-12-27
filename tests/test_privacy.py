"""No command of a Task that handles a sample leaves a file, or writes a message, that tells every user of the cluster about the person."""

import json
import re
import subprocess
import sys

import pytest
from run_directory import environment
from workspace import ROOT

EXAMPLES = sorted(ROOT.glob("packages/tools/*/example/workflow.py"))
# These handle no sample, so their files may be open.
NO_SAMPLE = {
    "count_lines": "the invented example of a package",
    **dict.fromkeys(["reference_fetch", "reference_samples", "reference_manifest", "depth_windows"], "public reference files"),
    **dict.fromkeys(["minimap2_index", "minigraph_index", "vg_index", "giraffe_index"], "an index of the reference"),
    **dict.fromkeys(["kmer_counts", "locus_database"], "the panel that Locityper makes of the reference"),
    "term_similarity": "a table of the Human Phenotype Ontology",
}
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


@pytest.fixture(scope="module")
def commands():
    """The commands of all examples, as [template, job, command]."""
    def of(workflow):
        extra = NOT_IN_AN_EXAMPLE.get(workflow.parents[1].name, "")
        result = subprocess.run([sys.executable, "-c", COMMANDS, extra], cwd=workflow.parent, text=True, capture_output=True,
                                env=environment(WORKFLOW_SIF="/local/a.sif", PYTHONDONTWRITEBYTECODE=1))
        assert result.returncode == 0, f"{workflow}\n{result.stderr}"
        return json.loads(result.stdout)
    return [job for workflow in EXAMPLES for job in of(workflow)]


def test_every_command_with_a_sample_first_closes_its_files_to_other_users(commands):
    """gwflow protects the results only. The files in work/ get the mode that the umask of the job gives them."""
    first = re.compile(r"(?:(?:[^\n']* )?bash -euo pipefail -c ')?umask o=\n")
    assert [f"{template}: {job}" for template, job, command in commands if template not in NO_SAMPLE and not first.match(command)] == []


def test_no_job_log_gets_the_messages_of_a_program_that_names_positions(commands):
    """`tabix` and `bcftools sort` name the positions of variants that are out of order. Their messages belong in a file in work/."""
    open_line = re.compile(r"^(?=.*(?:tabix --preset (?:vcf|bed)|bcftools sort) )(?!.* 2> \w+\.log)", re.MULTILINE)
    assert [f"{template}: {job}" for template, job, command in commands if template not in NO_SAMPLE and open_line.search(command)] == []


def test_no_job_log_repeats_a_file_of_messages(commands):
    """The last line may go there after the exit status 3, because then our own program wrote it for the operator."""
    shown = {line.strip() for template, _, command in commands if template not in NO_SAMPLE
             for line in re.findall(r"^.*\.log\b.* >&2.*$", command, re.MULTILINE) if "echo" not in line and "work directory of this job" not in line}
    assert {line for line in shown if not re.fullmatch(r"tail -n 1 \w+\.log >&2", line)} == set()


def test_no_template_is_missing_above(commands):
    """A new template must be in the example of its package or in NOT_IN_AN_EXAMPLE."""
    written = {name for source in ROOT.glob("packages/tools/*/src/**/*.py") for name in re.findall(r"@task_template\ndef (\w+)", source.read_text())}
    assert len(written) > 60 and written - {template for template, _, _ in commands} - NO_SAMPLE.keys() == set()
    assert NO_SAMPLE.keys() <= written
