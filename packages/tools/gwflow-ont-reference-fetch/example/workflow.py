import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_reference_fetch import BundledFile, FetchParameters, SourceFile, reference_fetch, reference_manifest

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
source = profile["source"]
image = os.environ.get("WORKFLOW_SIF")
gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
genome = gwf.task(
    reference_fetch(
        source=SourceFile(checksum=source["checksum"], copy="genome.fa.gz"),
        parameters=FetchParameters("genome.fa", decompress=True),
        image=image,
    ),
    alias="fetch",
    key="fasta",
    result_dir="files/fasta",
)
gwf.task(
    reference_manifest(
        release=profile["release"],
        files={"fasta": BundledFile(genome.outputs["file"], "../files/fasta/genome.fa", source=source)},
        basecall_models=profile["basecall_models"],
        image=image,
    ),
    alias="manifest",
    result_dir="bundle",
)
