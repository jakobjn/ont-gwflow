"""The public nanopore reads of the GIAB genomes, which only the benchmark uses."""

import json
from dataclasses import dataclass
from importlib.resources import files


@dataclass(frozen=True)
class PublicRun:
    """One published alignment of one flow cell. The run ID is in its read group."""

    genome: str
    flow_cell: str
    run_id: str
    url: str
    checksum: str


PUBLIC_RUNS = {run["run_id"]: PublicRun(**run) for run in json.loads(files(__package__).joinpath("public-reads.json").read_text())["runs"]}
