"""What a person does with the evaluation of a release."""

import argparse
import hashlib
import json
import os
import uuid
from datetime import date
from pathlib import Path

from gwflow_ont_release_manifest import ACCEPTANCE_SCHEMA, content_sha256
from gwflow_ont_samples import schema_problems

from .inputs import read_manifest


def main():
    parser = argparse.ArgumentParser(prog="gwflow-ont-acceptance", description=__doc__)
    commands = parser.add_subparsers(required=True, metavar="COMMAND")
    command = commands.add_parser("checksum", help="Print the checksum of a release, which the evidence must state.")
    command.add_argument("release", type=Path, help="The manifest of the release")
    command.set_defaults(function=checksum)
    command = commands.add_parser("attach", help="Accept a release for the classes of variants that the evidence supports.",
                                  description="Add an acceptance record to the manifest of a release. Reports then have the mark \"Not validated for clinical "
                                              "use\" only for the classes that cannot be claimed.")
    command.add_argument("release", type=Path, help="The manifest of the release. It is changed.")
    command.add_argument("--evaluation", type=Path, required=True, help="The evaluation.json of this release")
    command.add_argument("--record", type=name, required=True, help="The document of the laboratory in which people signed the acceptance")
    command.add_argument("--accepted-on", type=day, required=True, metavar="DATE", help="The date of the acceptance, such as 2027-03-01")
    command.set_defaults(function=attach)
    args = parser.parse_args()
    try:
        args.function(args)
    except ValueError as error:
        parser.error(str(error))


def name(text):
    if not text.strip():
        raise argparse.ArgumentTypeError("name the document")
    return text


def day(text):
    try:
        return date.fromisoformat(text).isoformat()
    except ValueError as error:
        raise argparse.ArgumentTypeError(f"write the date as 2027-03-01: {error}") from error


def checksum(args):
    print(content_sha256(read_manifest(args.release)))


def attach(args):
    manifest = read_manifest(args.release)
    if earlier := manifest.get("acceptance"):
        raise ValueError(f"{args.release} has an acceptance record already, {earlier.get('record')}. Remove it first if it no longer holds.")
    record, first_result_on = acceptance(args)
    if record["manifest_sha256"] != content_sha256(manifest):
        raise ValueError(f"The evaluation is for another release than {args.release}")
    if args.accepted_on < first_result_on:
        raise ValueError(f"The acceptance of {args.accepted_on} is before the first result of {first_result_on}")
    claimed = [entry["title"] for entry in record["classes"] if entry["claimable"]]
    if not claimed:
        raise ValueError("No class of variants can be claimed, so there is nothing to accept")
    replace(args.release, json.dumps(manifest | {"acceptance": record}, indent=2, sort_keys=True) + "\n")
    print(f"{args.release} is accepted for {'; '.join(claimed)}.")
    if others := [entry["title"] for entry in record["classes"] if not entry["claimable"]]:
        print(f"Reports still say \"Not validated for clinical use\" for {'; '.join(others)}.")


def acceptance(args):
    """The acceptance record that an evaluation gives, and the date of the first result."""
    try:
        content = args.evaluation.read_bytes()
        evaluation = json.loads(content)
        record = {"schema_version": 2, "outcome": "accepted", "record": args.record, "accepted_on": args.accepted_on, "criteria": evaluation["criteria"]["name"],
                  "campaigns": evaluation["campaigns"], "evaluation_sha256": hashlib.sha256(content).hexdigest(), "release": evaluation["release"], "manifest_sha256": evaluation["manifest_sha256"],
                  "classes": [{field: value for field, value in entry.items() if field != "not_counted"} for entry in evaluation["classes"]]}
        first_result_on = evaluation["first_result_on"]
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as error:
        raise ValueError(f"{args.evaluation} is not an evaluation: {error!r}") from error
    if problems := schema_problems(record, ACCEPTANCE_SCHEMA):
        raise ValueError("\n  ".join([f"{args.evaluation} is not an evaluation:", *problems]))
    return record, first_result_on


def replace(path, text):
    """Replace the file in one step, so that an interrupted command leaves no partial manifest. Its mode stays as it is."""
    path = path.resolve()
    temporary = path.with_name(f".{path.name}.{uuid.uuid4().hex}")
    try:
        temporary.write_text(text)
        temporary.chmod(path.stat().st_mode & 0o777)
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)
