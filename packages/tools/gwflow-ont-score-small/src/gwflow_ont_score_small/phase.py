"""Count the places inside a phase block where the haplotypes of the calls change sides, from the tables of vcfdist.

A Task runs the text of this file with the Python of its image, so it uses only the standard library.
"""

import collections
import csv
import json
import sys
from pathlib import Path

# Each is a place between two neighbors. A switch lasts until the next one, and a flip is a single group on the wrong side, with a place before and after it.
PLACES = {"SWITCH_ERR": "switch", "FLIP_BEG": "flip_start", "FLIP_END": "flip_end"}


def table(path):
    with path.open() as lines:
        yield from csv.DictReader(lines, delimiter="\t")


def main(document, directory):
    document, directory = json.loads(document), Path(directory)
    document["input"] = {side: json.loads(Path(f"{side}.counts.json").read_text()) for side in ("truth", "calls")}
    # A group of vcfdist holds variants that are close to each other, and mostly just one. `?` is a group that fits both ways, such as a missed or a homozygous variant.
    blocks = collections.Counter((group["CONTIG"], group["PHASE_BLOCK"]) for group in table(directory / "superclusters.tsv") if group["SC_PHASE"] != "?")
    errors = [{"type": PLACES[error["SWITCH_TYPE"]], "chromosome": error["CONTIG"], "start": error["START"], "end": error["STOP"]}
              for error in table(directory / "switchflips.tsv")]
    neighbors = blocks.total() - len(blocks)
    document["compared"] = {"groups": blocks.total(), "blocks": len(blocks), "neighbors": neighbors}
    kinds = collections.Counter(error["type"] for error in errors)
    document["errors"] = {"switches": kinds["switch"], "flips": kinds["flip_start"], "wrong_neighbors": len(errors)}
    document["error_rate"] = {"value": round(len(errors) / neighbors, 6), "reason": None} if neighbors else {
        "value": None, "reason": "no two variants in one phase block to compare"}
    with open("errors.tsv", "w", newline="") as stream:
        writer = csv.DictWriter(stream, ["type", "chromosome", "start", "end"], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(errors)
    Path("phase.json").write_text(json.dumps(document, indent=2) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
