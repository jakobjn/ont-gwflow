"""Estimate a karyotype from the depth of windows. The Task carries this text in its command, so it uses only the standard library.

Usage: estimate.py PARAMETERS, where PARAMETERS is a JSON object. It reads windows.bed.gz, unless the parameters say why there is none.
A karyotype is a finding, and other users can often read job logs. So this program prints nothing.
"""

import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

AUTOSOMES = [f"chr{number}" for number in range(1, 23)]
CHROMOSOMES = [*AUTOSOMES, "chrX", "chrY"]
UNKNOWN = "not_confident"


def main():
    parameters = json.loads(sys.argv[1])
    depths = {} if parameters["not_measured"] else median_depths("windows.bed.gz")
    missing = [chromosome for chromosome in CHROMOSOMES if chromosome not in depths]
    # The median of all autosomes stands for two copies, so a few chromosomes with another number do not shift it.
    two_copies = None if missing else median(depths[chromosome] for chromosome in AUTOSOMES)
    nothing = why_nothing_is_known(parameters, missing, two_copies)
    copies = {} if nothing else {chromosome: round(2 * depths[chromosome] / two_copies, 3) for chromosome in CHROMOSOMES}
    whole, unclear = round_copies(copies, parameters["max_copy_deviation"])

    reason = nothing or " ".join(unclear.values()) or None
    karyotype = describe(whole) if len(whole) == len(CHROMOSOMES) else UNKNOWN
    sex_chromosomes = "X" * whole["chrX"] + "Y" * whole["chrY"] if {"chrX", "chrY"} <= whole.keys() else UNKNOWN
    write("karyotype.json", {
        "schema_version": 1, "karyotype": karyotype, "sex_chromosomes": sex_chromosomes, "reason": reason, "autosome_depth": two_copies,
        "chromosomes": [{"chromosome": chromosome, "depth": depths[chromosome], "copies": copies.get(chromosome)}
                        for chromosome in CHROMOSOMES if chromosome in depths],
    })

    if "chrY" in whole:
        sex = ("male" if whole["chrY"] else "female", None)
    else:
        sex = (None, nothing or unclear["chrY"])
    metrics = {
        "karyotype": (None, reason) if karyotype == UNKNOWN else (karyotype, None),
        "sex": sex,
        "x_copies": (copies.get("chrX"), nothing),
        "y_copies": (copies.get("chrY"), nothing),
    }
    write("metrics.json", {"schema_version": 1, "metrics": [{"metric": metric, "value": value, "reason": why}
                                                            for metric, (value, why) in metrics.items()]})


def median_depths(path):
    depths = defaultdict(list)
    with gzip.open(path, "rt") as windows:
        for line in windows:
            chromosome, *_, depth = line.split()
            depths[chromosome].append(float(depth))
    return {chromosome: median(values) for chromosome, values in depths.items()}


def why_nothing_is_known(parameters, missing, two_copies):
    if parameters["not_measured"]:
        return parameters["not_measured"]
    if missing:
        return f"There are no windows on {', '.join(missing)}."
    if two_copies < parameters["min_autosome_depth"]:
        return f"The median depth of the autosomes is {two_copies}, below {parameters['min_autosome_depth']}."
    return None


def round_copies(copies, max_deviation):
    """The whole number of copies of each clear chromosome, and a sentence about each of the others."""
    whole, unclear = {}, {}
    for chromosome, number in copies.items():
        if abs(number - round(number)) > max_deviation:
            unclear[chromosome] = f"{chromosome} has {number:g} copies, which is not near a whole number."
        elif chromosome == "chrX" and round(number) == 0:
            unclear[chromosome] = "There is no copy of chrX, which is not plausible."
        else:
            whole[chromosome] = round(number)
    return whole, unclear


def describe(whole):
    """The karyotype in the style of ISCN: the number of chromosomes, the sex chromosomes, and the other gains and losses."""
    changes = [f"{'+' if whole[chromosome] > 2 else '-'}{chromosome.removeprefix('chr')}"
               for chromosome in AUTOSOMES for _ in range(abs(whole[chromosome] - 2))]
    return ",".join([str(sum(whole.values())), "X" * whole["chrX"] + "Y" * whole["chrY"], *changes])


def write(path, document):
    Path(path).write_text(json.dumps(document, indent=2) + "\n")


if __name__ == "__main__":
    main()
