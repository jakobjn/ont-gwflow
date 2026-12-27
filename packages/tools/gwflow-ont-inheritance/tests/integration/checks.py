"""One check for each family of families.json, whose files are in a directory with its name."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_inheritance import CheckParameters, family_check
from gwflow_ont_integrated_callset import IntegratedCallset

given = json.loads(Path("families.json").read_text())
gwf = Workflow()


def calls(family, person):
    files = {"vcf": "integrated.vcf.gz", "tbi": "unused", "findings": "findings.json", "unanswered": "unused", "unanswered_tbi": "unused",
             "callable": "callable.bed.gz", "callable_tbi": "unused", "genes": "unused"}
    return IntegratedCallset(f"{person}.A3", **{name: f"{family}/{person}/{file}" for name, file in files.items()})


for family, people in given["families"].items():
    people = {role: calls(family, person) for role, person in people.items()}
    gwf.task(
        family_check(family=family, **people, parameters=CheckParameters(**given["parameters"]), image=os.environ["WORKFLOW_SIF"]),
        alias="family_check", key=f"{family}.A3", result_dir=family)
