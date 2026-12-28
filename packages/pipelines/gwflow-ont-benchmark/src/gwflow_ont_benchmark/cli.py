"""The commands that an operator runs before and after gwflow."""

import argparse
import json
import sys
from pathlib import Path

from gwflow_ont_read_intake import decoder
from gwflow_ont_reference_bundle import BundleError
from gwflow_ont_reference_fetch import load_bundle

from .campaign import CampaignError, campaign_arms, checked_campaign
from .cpu_hours import CpuHoursError, cpu_hours
from .validate import deliveries, validate


def main():
    parser = argparse.ArgumentParser(prog="gwflow-ont-benchmark", description=__doc__)
    commands = parser.add_subparsers(required=True, metavar="COMMAND")
    command = commands.add_parser("validate", help="Check a campaign, and write the manifest that the workflow reads.",
                                  description="Check the genomes, their purpose, and the checksums of the reference bundle, and report every problem. Of a published "
                                              "alignment, only the header and the end are read. A delivery of the laboratory is read to its end, so run this as a Slurm job.")
    command.add_argument("manifest", type=Path, help="The campaign manifest")
    command.add_argument("--bundle", type=Path, required=True, help="The manifest of the reference bundle, with the truth sets")
    command.add_argument("--image", type=Path, help="The image of gwflow-ont-read-intake. Only uCRAM files need it")
    command.add_argument("--jobs", type=int, default=1, help="Files to read at the same time (default: %(default)s)")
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
    if args.jobs < 1:
        args.command.error("--jobs must be at least 1")
    try:
        document, _ = checked_campaign(args.manifest)
        samtools = decoder(args.image, deliveries(document, args.manifest.absolute().parent))
        bundle = load_bundle(args.bundle)
    except CampaignError as error:
        problems = error.problems
    except (OSError, BundleError, ValueError) as error:
        args.command.error(str(error))
    else:
        problems = validate(document, args.manifest.absolute().parent, bundle=bundle, samtools=samtools, jobs=args.jobs)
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
