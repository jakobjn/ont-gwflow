"""Compare the files of a campaign with its manifest.

Of a published alignment, only the header and the end are read, because it has about 100 GB. The first job compares its checksum. A delivery of the laboratory is
read to its end, with the check of production.
"""

import gzip
import os
import struct
import zlib
from collections import defaultdict

from gwflow_ont_giab_reset import genome_bases
from gwflow_ont_read_intake import END_OF_FILE, Delivery, ReadGroup, ReadSet, absolute, check_files
from gwflow_ont_science_profile import science_parameters

from .models import ACCEPTED_MODELS, model_problems


def validate(document, directory, *, bundle, samtools=None, jobs=1):
    """Return every problem of the files of a checked campaign. Fill in the absolute paths, and the models and records of each run, which the workflow needs."""
    problems = []
    min_read_quality = science_parameters("intake")["min_read_quality"]
    models, bases = defaultdict(set), defaultdict(int)
    for genome in document["genomes"]:
        for run in genome["runs"]:
            if "path" in run:
                run["path"] = str(absolute(directory, run["path"]))
                groups, found = alignment_problems(f"{genome['key']}.{run['key']}", genome["key"], run)
                problems += found
                models[genome["key"]] |= models_of(run, groups)
    files = deliveries(document, directory)
    records = defaultdict(ReadSet)
    for file, inspection in zip(files, check_files(files, accepted=ACCEPTED_MODELS, refuse=problems.append, samtools=samtools, jobs=jobs,
                                                   min_read_quality=min_read_quality)):
        file.file["path"] = str(file.path)
        models[file.genome] |= models_of(file.run, inspection.read_groups)
        records[file.run_name] += inspection.records
        bases[file.genome] += inspection.usable_bases
        file.run["records"] = records[file.run_name].identity()
    problems += [f"{name}: the files have no reads" for name, content in records.items() if not (content.count or problems)]
    for genome in document["genomes"]:
        problems += model_problems(genome["key"], models[genome["key"]])
    if not problems:
        problems += depth_problems(document, bundle, bases, min_read_quality)
    return problems


def deliveries(document, directory):
    """The files of all runs that are deliveries."""
    return [Delivery({"key": genome["key"], "sample_id": run["sample_id"]}, run, file, absolute(directory, file["path"]), genome=genome["key"])
            for genome in document["genomes"] for run in genome["runs"] for file in run.get("files", ())]


def models_of(run, groups):
    """The pairs of models in the read groups of a run. The run gets one of them, and `model_problems` refuses several."""
    pairs = {(group.basecall_model, group.modified_base_model) for group in groups}
    if pairs:
        run["basecall_model"], run["modified_base_model"] = next(iter(pairs))
    return pairs


def depth_problems(document, bundle, bases, min_read_quality):
    """The reset would refuse a genome with less depth than the campaign asks for. Nobody has counted the reads of a published alignment, so only the job can tell."""
    counted = [genome["key"] for genome in document["genomes"] if all("files" in run for run in genome["runs"])]
    size = genome_bases(bundle.path("fasta")) if counted else 0
    for genome in counted:
        if size and document["depth"] > bases[genome] / size:
            yield (f"{genome}: the reads with a mean Q-score of at least {min_read_quality} have a depth of {bases[genome] / size:.2f}, "
                   f"so they cannot be downsampled to {document['depth']}")


def alignment_problems(name, genome, run):
    """The read groups of a published alignment, and why it cannot be used."""
    try:
        groups = read_groups(run["path"])
    except (OSError, EOFError, ValueError, struct.error, zlib.error) as error:
        return [], [f"{name}: cannot read {run['path']} as a BAM file: {error}"]
    return groups, [*origin_problems(name, genome, run["run_id"], groups)]


def read_groups(path):
    """The read groups in the header of an aligned BAM file. Its reads are not opened."""
    with gzip.open(path) as stream:
        if stream.read(4) != b"BAM\1":
            raise ValueError("it has another format")
        length, = struct.unpack("<I", stream.read(4))
        header = stream.read(length).decode()
        chromosomes, = struct.unpack("<I", stream.read(4))
    if not chromosomes:
        raise ValueError("it has no alignment. Give the files of a sequencer as sample_id and files")
    with open(path, "rb") as stream:
        stream.seek(-len(END_OF_FILE["uBAM"]), os.SEEK_END)
        if stream.read() != END_OF_FILE["uBAM"]:
            raise ValueError("it is cut off, because the end-of-file marker is missing")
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
