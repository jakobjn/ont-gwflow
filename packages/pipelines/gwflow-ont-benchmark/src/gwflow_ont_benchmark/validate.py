"""Compare the header of every BAM file with the campaign. The first job compares the checksums, because the files have about 100 GB."""

import gzip
import os
import struct
import zlib

from gwflow_ont_read_intake import ReadGroup

from .campaign import campaign_problems
from .models import model_problems


def validate(document, directory):
    """Return every problem. Fill in the absolute path and the models of each run, which the workflow needs."""
    if problems := campaign_problems(document):
        return problems
    for genome in document["genomes"]:
        models = set()
        for run in genome["runs"]:
            name = f"{genome['key']}.{run['key']}"
            run["path"] = os.path.abspath(directory / run["path"])
            try:
                groups = read_groups(run["path"])
            except (OSError, EOFError, ValueError, struct.error, zlib.error) as error:
                problems.append(f"{name}: cannot read {run['path']} as a BAM file: {error}")
                continue
            problems += origin_problems(name, genome["key"], run["run_id"], groups)
            for group in groups:
                run["basecall_model"], run["modified_base_model"] = group.basecall_model, group.modified_base_model
                models.add((group.basecall_model, group.modified_base_model))
        problems += model_problems(genome["key"], models)
    return problems


def read_groups(path):
    """The read groups in the header of a BAM file. Its reads are not opened."""
    with gzip.open(path) as stream:
        if stream.read(4) != b"BAM\1":
            raise ValueError("it has another format")
        length, = struct.unpack("<I", stream.read(4))
        header = stream.read(length).decode()
    return [ReadGroup.from_line(line) for line in header.splitlines() if line.startswith("@RG\t")]


def origin_problems(name, genome, run_id, groups):
    """Compare the read groups with the genome and the run, because a swapped file could bring the test genome into the fit."""
    if not groups:
        yield f"{name}: the file has no read groups, so its genome, run, and models are unknown"
    for group in groups:
        if group.run_id != run_id:
            yield f"{name}: the file holds the run {group.run_id}, but the manifest says {run_id}"
        samples = [sample for sample in (group.sample, group.barcode) if sample]
        if genome not in map(str.upper, samples):
            yield f"{name}: the reads are of {' and '.join(samples) or 'an unknown sample'}, not of {genome}"
