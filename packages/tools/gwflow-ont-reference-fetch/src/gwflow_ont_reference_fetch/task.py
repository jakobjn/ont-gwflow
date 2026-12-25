import json
import shlex
from collections.abc import Mapping, Sequence
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_ont_reference_bundle import ReferenceBundle

from .inputs import BundledFile, DepthRegions, SampledFile, SourceFile
from .parameters import FetchParameters, WindowParameters
from .resources import Resources


def _image(path):
    if path is not None:
        path = Path(path)
        if not path.is_absolute() or not path.name:
            raise ValueError("image must be an absolute path to a staged SIF")
        return path
    manifest = json.loads(files(__package__).joinpath("image-manifest.json").read_text())
    if not manifest:
        raise ValueError("This build has no published image. Pass image= with an absolute SIF path.")
    return manifest["runtime"]["registry_ref"]


def _command(script, *args):
    """Embed a script of this package in the command, because gwflow tracks only the command."""
    program = files(__package__).joinpath(script).read_text()
    return shlex.join(["micromamba", "run", "-p", "/opt/conda/envs/runtime", "python", "-Ic", program, *args])


@task_template
def reference_fetch(
    *,
    source: SourceFile,
    parameters: FetchParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain a published file after checking its checksum."""
    if not isinstance(source, SourceFile) or not isinstance(parameters, FetchParameters):
        raise TypeError("Expected SourceFile and FetchParameters")
    if not isinstance(resources, Resources):
        raise TypeError("Expected Resources")
    task = Task(inputs=[])
    # The checksum alone identifies the input. Reuse therefore survives a new URL, or a copy that is deleted later.
    source = task.logical_input(
        "source",
        identity={"checksum": source.checksum},
        files={"copy": source.copy} if source.copy else {"listed_in": source.listed_in},
        metadata={} if source.copy else {"url": source.url},
    )
    outputs = [parameters.filename, "versions.json"]
    target = task.target("fetch", inputs=[source], outputs=outputs, cores=1,
                         memory=resources.memory, walltime=resources.walltime, image=_image(image))
    target << _command("fetch.py", parameters.filename, "decompress" if parameters.decompress else "keep")
    for name, path in zip(("file", "versions"), outputs):
        task.retain(name, source=target.output(path), path=path)
    return task


@task_template
def reference_samples(
    *,
    files: Mapping[str, SampledFile],
    samples: Sequence[str],
    excluded_contigs: Sequence[str],
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the list of the samples in every file. Fail if one is not in `samples`, or if a file holds an excluded contig.

    An excluded contig is a part of an accepted genome that comes from another person, such as CHM13#chrY.
    """
    if not all(isinstance(file, SampledFile) for file in files.values()) or not isinstance(resources, Resources):
        raise TypeError("Expected SampledFile and Resources")
    if not files or not samples:
        raise ValueError("Provide at least one file and one sample")
    staged = {f"files/{name}": file.file for name, file in files.items()}
    task = Task(inputs=staged.values())
    outputs = ["samples.json", "versions.json"]
    target = task.target("samples", inputs=task.inputs, stage_as=staged, outputs=outputs, cores=1,
                         memory=resources.memory, walltime=resources.walltime, image=_image(image))
    formats = {name: file.format for name, file in files.items()}
    target << _command("samples.py", *map(json.dumps, (formats, list(samples), list(excluded_contigs))))
    for name, path in zip(("samples", "versions"), outputs):
        task.retain(name, source=target.output(path), path=path)
    return task


@task_template
def depth_windows(
    *,
    regions: DepthRegions,
    parameters: WindowParameters,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain a BED file with windows for measuring the depth, and their number and length on each chromosome.

    The windows lie in the included regions, share no base with an excluded one, and do not overlap.
    """
    if not isinstance(regions, DepthRegions) or not isinstance(parameters, WindowParameters) or not isinstance(resources, Resources):
        raise TypeError("Expected DepthRegions, WindowParameters, and Resources")
    staged = {f"regions/{name}": file for name, file in {**regions.included, **regions.excluded}.items()} | {"reference.fa.fai": regions.fai}
    task = Task(inputs=staged.values())
    outputs = ["depth_regions.bed", "summary.json", "versions.json"]
    target = task.target("windows", inputs=task.inputs, stage_as=staged, outputs=outputs, cores=1,
                         memory=resources.memory, walltime=resources.walltime, image=_image(image))
    options = asdict(parameters) | {"included": [*regions.included], "excluded": [*regions.excluded]}
    target << _command("windows.py", json.dumps(options))
    for name, path in zip(("windows", "summary", "versions"), outputs):
        task.retain(name, source=target.output(path), path=path)
    return task


@task_template
def reference_manifest(
    *,
    release: str,
    files: Mapping[str, BundledFile],
    basecall_models: Sequence[Mapping],
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Retain the manifest of a reference bundle, with the size and SHA-256 of every file."""
    if not all(isinstance(file, BundledFile) for file in files.values()):
        raise TypeError("Expected BundledFile")
    if not isinstance(resources, Resources):
        raise TypeError("Expected Resources")
    document = {
        "schema_version": 1,
        "release": release,
        "files": {name: file.entry for name, file in files.items()},
        "basecall_models": list(basecall_models),
    }
    _check(document)

    staged = {f"files/{name}": file.file for name, file in files.items()}
    # Several files can come from one Task, but gwflow stages each input only once.
    versions = []
    version_paths = {}
    for name, file in files.items():
        if file.versions is None:
            continue
        if file.versions not in versions:
            versions.append(file.versions)
        version_paths[name] = f"versions/{versions.index(file.versions)}.json"
        staged[version_paths[name]] = file.versions

    task = Task(inputs=staged.values())
    outputs = ["bundle.json", "versions.json"]
    target = task.target("manifest", inputs=task.inputs, stage_as=staged, outputs=outputs, cores=1,
                         memory=resources.memory, walltime=resources.walltime, image=_image(image))
    target << _command("manifest.py", json.dumps(document), json.dumps(version_paths))
    for name, path in zip(("bundle", "versions"), outputs):
        task.retain(name, source=target.output(path), path=path)
    return task


def _check(document):
    """Refuse a document that the job could not turn into a valid manifest."""
    document = json.loads(json.dumps(document))
    for entry in document["files"].values():
        entry |= {"size": 0, "sha256": "0" * 64}
        if "built_by" in entry:
            entry["built_by"]["version"] = "reported by the job"
    ReferenceBundle.from_document(document, ".")
