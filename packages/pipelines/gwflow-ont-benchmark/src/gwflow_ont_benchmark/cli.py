"""The command that an operator runs before gwflow."""

import argparse
import json
import sys
from pathlib import Path

from .validate import validate


def main():
    parser = argparse.ArgumentParser(prog="gwflow-ont-benchmark", description=__doc__)
    commands = parser.add_subparsers(required=True, metavar="COMMAND")
    command = commands.add_parser("validate", help="Check a campaign, and write the manifest that the workflow reads.",
                                  description="Check the genomes, their purpose, and the header of every BAM file, and report every problem.")
    command.add_argument("manifest", type=Path, help="The campaign manifest")
    command.add_argument("--output", type=Path, default=Path("campaign.json"), help="Where to write the manifest for the workflow "
                                                                                    "(default: %(default)s)")
    args = parser.parse_args()
    if not args.output.parent.is_dir():
        command.error(f"{args.output.parent} is not a directory")
    try:
        document = json.loads(args.manifest.read_text())
    except OSError as error:
        command.error(str(error))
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
