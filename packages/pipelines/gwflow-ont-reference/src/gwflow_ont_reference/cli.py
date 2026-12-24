"""Prepare and check reference bundles."""

import argparse
import sys

from gwflow_ont_reference_bundle import BundleError
from gwflow_ont_reference_fetch import check, download, load_bundle

from .definition import load_definition


def download_sources(args):
    """Download every source into downloads/, for a cluster whose nodes have no internet access."""
    definition = load_definition(args.definition)
    problems = []
    for name, source in definition.sources.items():
        path = definition.download_path(source)
        try:
            fetch_copy(source, path)
        except (OSError, ValueError) as error:
            problems.append(f"{name}: {error}")
        else:
            print(f"{name}: {path} is ready", flush=True)
    if problems:
        raise BundleError(args.definition, problems)


def fetch_copy(source, path):
    checksum = source.record["checksum"]
    if path.exists():
        check(path, checksum)
        return
    if "url" not in source.record:
        raise FileNotFoundError(f"Put the file at {path}. {source.record['note']}")
    path.parent.mkdir(exist_ok=True)
    partial = path.with_name(f"{path.name}.partial")
    download(source.record["url"], partial)
    try:
        check(partial, checksum)
    except ValueError:
        partial.unlink()
        raise
    partial.rename(path)


def verify(args):
    """Check that every file of a bundle matches its manifest, and list the files with a doubt about clinical use."""
    bundle = load_bundle(args.bundle)
    print(f"{bundle.release}: {len(bundle.files)} files match the manifest")
    for name, file in bundle.files.items():
        if "clinical_use" in file.source:
            print(f"{name}: clinical use is {file.source['clinical_use']}. {file.source.get('note', '')}".rstrip())


def main():
    parser = argparse.ArgumentParser(prog="ont-reference", description=__doc__)
    commands = parser.add_subparsers(required=True, metavar="COMMAND")
    subparser = commands.add_parser("download", help=download_sources.__doc__, description=download_sources.__doc__)
    subparser.add_argument("definition", nargs="?", default="reference.json", help="Default: %(default)s")
    subparser.set_defaults(function=download_sources)
    subparser = commands.add_parser("verify", help=verify.__doc__, description=verify.__doc__)
    subparser.add_argument("bundle", help="The bundle.json of a release")
    subparser.set_defaults(function=verify)
    args = parser.parse_args()
    try:
        args.function(args)
    except BundleError as error:
        sys.exit(str(error))
