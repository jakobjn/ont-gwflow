"""Check a delivery against its run manifest and the accepted basecall models."""

from collections import defaultdict
from dataclasses import replace

from gwflow_ont_read_intake import Delivery, ReadSet, absolute, check_files, describe
from gwflow_ont_samples import Records, RunManifest, manifest_problems, members


def deliveries(document, directory):
    """List the files to read. Relative paths start at the directory of the manifest."""
    return [Delivery(sample, run, file, absolute(directory, file["path"]))
            for sample in members(document, "samples") if sample.get("closed") is not True
            for run in members(sample, "runs") for file in members(run, "files")
            if isinstance(file.get("path"), str) and file["path"]]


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
    for name, models in {file.run_name: file.models for file in files}.items():
        if models and models not in accepted:
            refuse(f"{name}: {describe(models)} is not accepted. Accepted: {'; '.join(sorted(map(describe, accepted)))}")
    contents = defaultdict(ReadSet)
    for file, inspection in zip(files, check_files(files, accepted=accepted, refuse=refuse, samtools=samtools, jobs=jobs)):
        contents[file.run_name] += inspection.records
    for name, content in contents.items():
        if not (content.count or refused):
            refuse(f"{name}: the files have no reads")
    if refused:
        return None
    return normalised(RunManifest.from_json(document), directory, contents)


def normalised(manifest, directory, contents):
    """Add what was found in the files, and make their paths absolute."""
    def run_with_records(sample, run):
        content = contents.get(sample.run_key(run))
        return replace(run, files=tuple(replace(file, path=str(absolute(directory, file.path))) for file in run.files),
                       records=Records(**content.identity()) if content else run.records)

    return replace(manifest, samples=tuple(
        replace(sample, runs=tuple(run_with_records(sample, run) for run in sample.runs)) for sample in manifest.samples))
