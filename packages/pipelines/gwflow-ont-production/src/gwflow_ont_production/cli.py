"""The commands that an operator runs beside gwflow."""

import argparse
import json
import os
import sys
import uuid
from pathlib import Path

from gwflow_ont_read_intake import samtools_command
from gwflow_ont_reference_bundle import BundleError
from gwflow_ont_reference_fetch import load_bundle

from .manifest import accepted_models
from .validate import deliveries, validate


def main():
    parser = argparse.ArgumentParser(prog="gwflow-ont-production", description=__doc__)
    commands = parser.add_subparsers(required=True, metavar="COMMAND")
    command = commands.add_parser("validate", help="Check a delivery, and write the manifest that the workflow reads.",
                                  description="Read every delivered file once, and report every problem. Only a delivery "
                                              "without problems gives a manifest for the workflow. For full-size samples, "
                                              "run this as a Slurm job.")
    command.add_argument("manifest", type=Path, help="The run manifest of the delivery")
    command.add_argument("--bundle", type=Path, required=True, help="The manifest of the reference bundle, which lists the "
                                                                    "accepted basecall models")
    command.add_argument("--output", type=Path, default=Path("run.json"), help="Where to write the normalised manifest "
                                                                               "(default: %(default)s)")
    command.add_argument("--image", type=Path, help="The image of gwflow-ont-read-intake. Only uCRAM files need it")
    command.add_argument("--jobs", type=int, default=1, help="Files to read at the same time (default: %(default)s)")
    args = parser.parse_args()
    return run_validate(args, command)


def run_validate(args, parser):
    problems = 0

    def report(problem):
        nonlocal problems
        problems += 1
        print(problem, file=sys.stderr, flush=True)

    if args.jobs < 1:
        parser.error("--jobs must be at least 1")
    if not args.output.parent.is_dir():
        parser.error(f"{args.output.parent} is not a directory")
    try:
        accepted = accepted_models(load_bundle(args.bundle))
    except BundleError as error:
        parser.error(str(error))
    try:
        document = json.loads(args.manifest.read_text())
    except OSError as error:
        parser.error(str(error))
    except ValueError as error:
        report(f"{args.manifest} is not valid JSON: {error}")
        document = None
    directory = args.manifest.absolute().parent
    if document is not None:
        samtools = decoder(args.image, deliveries(document, directory), parser)
        manifest = validate(document, directory, accepted=accepted, report=report, samtools=samtools, jobs=args.jobs)
    if problems:
        kept = f" {args.output} from an earlier check was not changed." if args.output.exists() else ""
        print(f"Refused with {problems} problem{'s' * (problems > 1)}. No manifest was written.{kept}", file=sys.stderr)
        return 1
    write(args.output, manifest.to_json())
    runs = [run for sample in manifest.open_samples for run in sample.runs]
    print(f"Accepted {sum(run.records.count for run in runs)} reads in {len(runs)} runs. Wrote {args.output}.")
    return 0


def decoder(image, files, parser):
    """The samtools command for uCRAM files, or None if there is no image and no file needs one."""
    if image and not image.is_file():
        parser.error(f"{image} is not a file")
    try:
        return samtools_command(image and image.absolute())
    except ValueError:
        if any(file.file.get("format") == "uCRAM" for file in files):
            parser.error("The delivery has uCRAM files. Pass --image with the image of gwflow-ont-read-intake to decode them")
        return None


def write(path, document):
    """Replace the file in one step, so that an interrupted command leaves no partial manifest.

    It holds referral data, so other users must never be able to read it.
    """
    temporary = path.with_name(f".{path.name}.{uuid.uuid4().hex}")
    try:
        with open(temporary, "x", opener=closed_to_others) as stream:
            stream.write(json.dumps(document, indent=2, ensure_ascii=False) + "\n")
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def closed_to_others(name, flags):
    """Create a file for its owner, and for the group if the umask allows it."""
    return os.open(name, flags, 0o660)
