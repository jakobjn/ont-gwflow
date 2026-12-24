"""Check a delivery against its run manifest and the accepted basecall models."""

import hashlib
import os
import tempfile
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, replace
from pathlib import Path

from gwflow_ont_read_intake import ReadSet, inspect, name_writer, repeated_names
from gwflow_ont_samples import Records, RunManifest, manifest_problems, members


@dataclass(frozen=True)
class Delivery:
    """One file of an open sample. The entries come from a manifest that may break its schema."""

    sample: dict
    run: dict
    file: dict
    path: Path

    @property
    def run_name(self):
        return f"{self.sample.get('key')}.{self.run.get('key')}"

    def __str__(self):
        return f"{self.run_name} {self.file['path']}"


def deliveries(document, directory):
    """List the files to read. Relative paths start at the directory of the manifest."""
    return [Delivery(sample, run, file, absolute(directory, file["path"]))
            for sample in members(document, "samples") if sample.get("closed") is not True
            for run in members(sample, "runs") for file in members(run, "files")
            if isinstance(file.get("path"), str) and file["path"]]


def absolute(directory, path):
    return Path(os.path.abspath(directory / path))


def validate(document, directory, *, accepted, report, samtools=None, jobs=1):
    """Pass each problem to `report` as soon as it is found. Return the normalised manifest if there was none."""
    refused = False

    def refuse(problem):
        nonlocal refused
        refused = True
        report(problem)

    for problem in manifest_problems(document):
        refuse(problem)
    files = deliveries(document, directory)
    for name, models in {file.run_name: declared_models(file.run) for file in files}.items():
        if models and models not in accepted:
            refuse(f"{name}: {describe(models)} is not accepted. Accepted: {'; '.join(sorted(map(describe, accepted)))}")
    contents = defaultdict(ReadSet)
    barcodes = defaultdict(set)
    with tempfile.TemporaryDirectory(prefix="validate-") as temporary, ProcessPoolExecutor(jobs) as pool:
        names = Path(temporary)
        futures = [pool.submit(read_file, file, samtools, names, number) for number, file in enumerate(files)]
        for file, future in zip(files, futures):
            inspection = future.result()
            for problem in [*inspection.problems, *mismatches(inspection.read_groups, file, accepted)]:
                refuse(f"{file} {problem}")
            barcodes[file.sample.get("key")] |= {group.barcode for group in inspection.read_groups
                                                 if group.barcode != group.sample}  # As in Dorado before SM held the barcode
            contents[file.run_name] += inspection.records
        for problem in duplicates(names, files):
            refuse(problem)
    for key, found in barcodes.items():
        if len(found) > 1:
            refuse(f"{key}: the files come from different barcodes: {', '.join(sorted(map(str, found)))}")
    for name, content in contents.items():
        if not (content.count or refused):
            refuse(f"{name}: the files have no reads")
    for problem in genotype_problems(document, directory):
        refuse(problem)
    if refused:
        return None
    return normalised(RunManifest.from_json(document), directory, contents)


def genotype_problems(document, directory):
    """Compare the independent genotypes of the open samples with their checksums. The Task reads their content."""
    for sample in members(document, "samples"):
        genotype = sample.get("genotype")
        if sample.get("closed") is True or not isinstance(genotype, dict) or not isinstance(genotype.get("path"), str):
            continue
        name = f"{sample.get('key')} {genotype['path']}"
        try:
            with absolute(directory, genotype["path"]).open("rb") as stream:
                found = hashlib.file_digest(stream, "sha256").hexdigest()
        except OSError as error:
            yield f"{name} cannot be read: {error.strerror}"
            continue
        if found != genotype.get("sha256"):
            yield f"{name} has the SHA-256 checksum {found}, but the manifest says {genotype.get('sha256')}"


def read_file(file, samtools, names, number):
    """Runs in a process of its own."""
    with name_writer(names, number) as store:
        return inspect(file.path, format=file.file.get("format"), sha256=file.file.get("sha256"), names=store, samtools=samtools)


def mismatches(read_groups, file, accepted):
    """Compare what the read groups of a file say with the manifest."""
    declared = declared_models(file.run)
    for group in read_groups:
        for what, found, stated in (("sample", group.sample, file.sample.get("sample_id")),
                                    ("run", group.run_id, file.run.get("run_id"))):
            if found is None:
                yield f"does not state the {what} of its reads"
            elif found != stated:
                yield f"holds reads of {what} {found}, but the manifest says {stated}"
        models = (group.basecall_model, group.modified_base_model)
        if declared and models != declared:
            verdict = "" if models in accepted else ", which is not accepted"
            yield f"was basecalled with {describe(models)}{verdict}, but the manifest says {describe(declared)}"


def duplicates(names, files):
    """Describe the read IDs that occur more than once, in one file or in several."""
    for (first, later), (count, example) in repeated_names(names).items():
        where = "more than once" if first == later else f"that {files[first]} also has"
        yield (f"{files[later]} has {count} read ID{'s' * (count > 1)} {where}, for example "
               f"{example.decode(errors='replace')}")


def declared_models(run):
    """The two models of a run, or None if the manifest does not state them properly."""
    models = run.get("basecall_model"), run.get("modified_base_model")
    return models if all(isinstance(model, str) for model in models) else None


def describe(models):
    basecall, modified = models
    return f"{basecall or 'an unknown model'} with {modified or 'no modified-base model'}"


def normalised(manifest, directory, contents):
    """Add what was found in the files, and make their paths absolute."""
    def run_with_records(sample, run):
        content = contents.get(sample.run_key(run))
        return replace(run, files=tuple(replace(file, path=str(absolute(directory, file.path))) for file in run.files),
                       records=Records(**content.identity()) if content else run.records)

    def with_absolute_paths(sample):
        genotype = sample.genotype and replace(sample.genotype, path=str(absolute(directory, sample.genotype.path)))
        return replace(sample, genotype=genotype, runs=tuple(run_with_records(sample, run) for run in sample.runs))

    return replace(manifest, samples=tuple(map(with_absolute_paths, manifest.samples)))
