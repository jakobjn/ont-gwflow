"""One Task for each sample of samples.json, whose files are in a directory with its name."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_annotation_result import AnnotationFiles
from gwflow_ont_candidate_ranking import TOOLS, Annotations, Database, GeneKnowledge, RankingParameters, candidate_ranking
from gwflow_ont_family_result import FamilyResult
from gwflow_ont_integrated_callset import IntegratedCallset

given = json.loads(Path("samples.json").read_text())
gwf = Workflow()
for sample, options in given["samples"].items():
    names = {"vcf": "integrated.vcf.gz", "findings": "findings.json", "genes": "genes.tsv"}
    unused = ("tbi", "unanswered", "unanswered_tbi", "callable", "callable_tbi")
    callset = IntegratedCallset(f"{sample}.A3", **{field: f"{sample}/{name}" for field, name in names.items()}, **dict.fromkeys(unused, f"{sample}/unused"))
    tools = {name: AnnotationFiles(f"{sample}/{name}.json", f"{sample}/{name}.jsonl.gz") if name in options["tools"] else f"The test does not run {name}." for name in TOOLS}
    parents = {field: f"{sample}/{name}" for field, name in {"family": "family.json", "origins": "origins.vcf.gz"}.items() if name in options["family"]}
    if "origins" in parents:
        parents |= dict.fromkeys(("origins_tbi", "new_variants", "joint_calls"), f"{sample}/unused")
    gwf.task(
        candidate_ranking(
            annotations=Annotations(callset, tools), family=FamilyResult(f"{sample}.A3", **parents) if parents else None, referral=f"{sample}/referral.json", knowledge=GeneKnowledge(**{name: f"bundle/{name}" for name in options["knowledge"]}),
            databases=[Database(**database) for database in given["databases"]], parameters=RankingParameters(**given["parameters"]), image=os.environ["WORKFLOW_SIF"]),
        alias="ranking", key=sample, result_dir=sample)
