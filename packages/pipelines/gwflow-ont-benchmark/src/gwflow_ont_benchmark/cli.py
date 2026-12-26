"""The commands that an operator runs before and after gwflow."""

import argparse
import json
import sys
from pathlib import Path

from .campaign import campaign_arms
from .cpu_hours import CpuHoursError, cpu_hours
from .validate import validate


def main():
    parser = argparse.ArgumentParser(prog="gwflow-ont-benchmark", description=__doc__)
    commands = parser.add_subparsers(required=True, metavar="COMMAND")
    command = commands.add_parser("validate", help="Check a campaign, and write the manifest that the workflow reads.",
                                  description="Check the genomes, their purpose, and the header of every BAM file, and report every problem.")
    command.add_argument("manifest", type=Path, help="The campaign manifest")
    command.add_argument("--output", type=Path, default=Path("campaign.json"), help="Where to write the manifest for the workflow "
                                                                                    "(default: %(default)s)")
    command.set_defaults(run=validate_campaign, command=command)
    command = commands.add_parser("cpu-hours", help="Add up what each arm of a finished campaign cost.",
                                  description="Read the accounting of Slurm for the jobs of the campaign in this directory. Run it as the user who ran the campaign.")
    command.add_argument("--since", required=True, metavar="DATE", help="A day before the first job, such as 2027-01-10. By default, Slurm knows only the jobs of today.")
    command.add_argument("--output", type=Path, default=Path("cpu-hours.json"), help="Where to write the result (default: %(default)s)")
    command.set_defaults(run=write_cpu_hours, command=command)
    args = parser.parse_args()
    if not args.output.parent.is_dir():
        args.command.error(f"{args.output.parent} is not a directory")
    return args.run(args)


def validate_campaign(args):
    try:
        document = json.loads(args.manifest.read_text())
    except OSError as error:
        args.command.error(str(error))
    except ValueError as error:
        problems = [f"{args.manifest} is not valid JSON: {error}"]
    else:
        problems = validate(document, args.manifest.absolute().parent)
    if problems:
        print(*problems, f"Refused with {len(problems)} problem{'s' * (len(problems) > 1)}. No manifest was written.", sep="\n", file=sys.stderr)
        return 1
    args.output.write_text(json.dumps(document, indent=2) + "\n")
    print(f"Accepted {', '.join(genome['key'] for genome in document['genomes'])} for the purpose {document['purpose']}. Wrote {args.output}.")
    return 0


def write_cpu_hours(args):
    try:
        campaign = json.loads(Path("campaign.json").read_text())
        found = cpu_hours([genome["key"] for genome in campaign["genomes"]], campaign_arms(campaign), args.since)
    except (OSError, CpuHoursError) as error:
        print(f"{error}. Nothing was written.", file=sys.stderr)
        return 1
    args.output.write_text(json.dumps(found, indent=2) + "\n")
    print(f"Wrote {args.output}.")
    return 0
