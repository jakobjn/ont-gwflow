"""One Task for each sample of samples.json, whose callset and databases are in a directory with its name."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_integrated_callset import IntegratedCallset
from gwflow_ont_known_variants import Collections, MatchParameters, Resources, known_variants

gwf = Workflow()
for sample, databases in json.loads(Path("samples.json").read_text()).items():
    unused = ("tbi", "findings", "unanswered", "unanswered_tbi", "callable", "callable_tbi", "genes")
    gwf.task(known_variants(callset=IntegratedCallset(f"{sample}.A3", vcf=f"{sample}/integrated.vcf.gz", **dict.fromkeys(unused, "unused")),
                            collections=Collections(**{name: f"{sample}/{name}.gz" for name in databases}), parameters=MatchParameters(max_distance=100, min_size_ratio=0.7, min_overlap=0.8),
                            resources=Resources(memory="1g"), image=os.environ["WORKFLOW_SIF"]), alias="known", key=sample, result_dir=sample)
