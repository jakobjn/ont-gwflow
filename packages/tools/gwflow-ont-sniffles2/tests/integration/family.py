"""Call each person of family.json alone, and then all of them together."""

import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_samples import AlignedSample
from gwflow_ont_sniffles2 import CallParameters, JointResources, Reference, Resources, sniffles2_call, sniffles2_joint

gwf = Workflow()
given = json.loads(Path("family.json").read_text())
reference = Reference("genome.fa", "genome.fa.fai", "repeats.bed")
image = os.environ["WORKFLOW_SIF"]
candidates = {}
for person in given["people"]:
    alone = gwf.task(
        sniffles2_call(alignment=AlignedSample(person, f"{person}/alignment.bam", f"{person}/alignment.bam.bai"), reference=reference,
                       parameters=CallParameters("auto", 20, 50), resources=Resources(cores=1, memory="1g"), image=image),
        alias="sniffles2", key=person, result_dir=person)
    candidates[person] = given["replaced"].get(person, alone.outputs["snf"])
gwf.task(sniffles2_joint(candidates=candidates, reference=reference, resources=JointResources(cores=1, memory="1g"), image=image), alias="joint", key="F1", result_dir="F1")
