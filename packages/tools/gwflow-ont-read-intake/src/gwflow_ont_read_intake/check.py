"""Check all files of a delivery together, for the `validate` command of a pipeline."""

import os
import tempfile
from collections import defaultdict
from collections.abc import Mapping
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path

from .delivery import inspect
from .names import name_writer, repeated_names
from .task import samtools_command


@dataclass(frozen=True)
class Delivery:
    """One file, with the entries of its sample, run, and file in a manifest, which may break its schema.

    `genome` names the GIAB genome of a benchmark. Without it, public reads are refused.
    """

    sample: Mapping
    run: Mapping
    file: Mapping
    path: Path
    genome: str | None = None

    @property
    def run_name(self):
        return f"{self.sample.get('key')}.{self.run.get('key')}"

    @property
    def models(self):
        """The two models of the run, or None if the manifest does not state them properly."""
        models = self.run.get("basecall_model"), self.run.get("modified_base_model")
        return models if all(isinstance(model, str) for model in models) else None

    def __str__(self):
        return f"{self.run_name} {self.file['path']}"


def absolute(directory, path):
    """The path of a file. A relative one starts at the directory of the manifest."""
    return Path(os.path.abspath(directory / path))


def decoder(image, files):
    """The samtools command for uCRAM files, or None if there is no image and no file needs one."""
    if image and not image.is_file():
        raise ValueError(f"{image} is not a file")
    try:
        return samtools_command(image and image.absolute())
    except ValueError:
        if any(file.file.get("format") == "uCRAM" for file in files):
            raise ValueError("The delivery has uCRAM files. Pass --image with the image of gwflow-ont-read-intake to decode them") from None
        return None


def check_files(files, *, accepted, refuse, samtools=None, jobs=1, min_read_quality=0):
    """Read every file once, and pass each problem to `refuse` as soon as it is found. Return what is in each file.

    `accepted` has the pairs of a basecall and a modified-base model that a run can have.
    """
    inspections, barcodes = [], defaultdict(set)
    with tempfile.TemporaryDirectory(prefix="validate-") as temporary, ProcessPoolExecutor(jobs) as pool:
        names = Path(temporary)
        futures = [pool.submit(_read_file, file, samtools, names, number, min_read_quality) for number, file in enumerate(files)]
        for file, future in zip(files, futures):
            inspection = future.result()
            inspections.append(inspection)
            for problem in [*inspection.problems, *_mismatches(inspection.read_groups, file, accepted)]:
                refuse(f"{file} {problem}")
            barcodes[file.sample.get("key")] |= {group.barcode for group in inspection.read_groups
                                                 if group.barcode != group.sample}  # As in Dorado before SM held the barcode
        for problem in _duplicates(names, files):
            refuse(problem)
    for key, found in barcodes.items():
        if len(found) > 1:
            refuse(f"{key}: the files come from different barcodes: {', '.join(sorted(map(str, found)))}")
    return inspections


def _read_file(file, samtools, names, number, min_read_quality):
    """Runs in a process of its own."""
    with name_writer(names, number) as store:
        return inspect(file.path, format=file.file.get("format"), sha256=file.file.get("sha256"), names=store, samtools=samtools,
                       genome=file.genome, min_read_quality=min_read_quality)


def _mismatches(read_groups, file, accepted):
    """Compare what the read groups of a file say with the manifest."""
    for group in read_groups:
        for what, found, stated in (("sample", group.sample, file.sample.get("sample_id")),
                                    ("run", group.run_id, file.run.get("run_id"))):
            if found is None:
                yield f"does not state the {what} of its reads"
            elif found != stated:
                yield f"holds reads of {what} {found}, but the manifest says {stated}"
        models = (group.basecall_model, group.modified_base_model)
        if file.models and models != file.models:
            verdict = "" if models in accepted else ", which is not accepted"
            yield f"was basecalled with {describe(models)}{verdict}, but the manifest says {describe(file.models)}"


def _duplicates(names, files):
    """Describe the read IDs that occur more than once, in one file or in several."""
    for (first, later), (count, example) in repeated_names(names).items():
        where = "more than once" if first == later else f"that {files[first]} also has"
        yield (f"{files[later]} has {count} read ID{'s' * (count > 1)} {where}, for example "
               f"{example.decode(errors='replace')}")


def describe(models):
    basecall, modified = models
    return f"{basecall or 'an unknown model'} with {modified or 'no modified-base model'}"
