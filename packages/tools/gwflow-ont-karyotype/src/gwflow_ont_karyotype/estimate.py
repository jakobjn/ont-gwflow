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
from typing import NamedTuple

AUTOSOMES = [f"chr{number}" for number in range(1, 23)]
CHROMOSOMES = [*AUTOSOMES, "chrX", "chrY"]
UNKNOWN = "not_confident"


def main():
    parameters = json.loads(sys.argv[1])
    bins = {} if parameters["not_measured"] else bin_depths("windows.bed.gz", parameters["bin_size"])
    depths = {chromosome: round(median(values), 3) for chromosome, values in bins.items()}
    missing = [chromosome for chromosome in CHROMOSOMES if chromosome not in depths]
    # The median of all autosomes stands for two copies, so a few chromosomes with another number do not shift it.
    two_copies = None if missing else round(median(depths[chromosome] for chromosome in AUTOSOMES), 3)
    nothing = why_nothing_is_known(parameters, missing, two_copies)
    share = parameters["bin_quantile"]
    copies = {} if nothing else {chromosome: Copies.of(bins[chromosome], two_copies, share) for chromosome in CHROMOSOMES}
    whole, unclear = round_copies(copies, parameters["max_copy_deviation"], share)

    reason = nothing or " ".join(unclear.values()) or None
    karyotype = describe(whole) if len(whole) == len(CHROMOSOMES) else UNKNOWN
    sex_chromosomes = "X" * whole["chrX"] + "Y" * whole["chrY"] if {"chrX", "chrY"} <= whole.keys() else UNKNOWN
    write("karyotype.json", {
        "schema_version": 1, "karyotype": karyotype, "sex_chromosomes": sex_chromosomes, "reason": reason, "autosome_depth": two_copies,
        "chromosomes": [{"chromosome": chromosome, "depth": depths[chromosome], "bins": len(bins[chromosome]),
                         **copies.get(chromosome, Copies())._asdict(), "whole_copies": whole.get(chromosome)} for chromosome in CHROMOSOMES if chromosome in depths],
    })

    metrics = {"karyotype": (None, reason) if karyotype == UNKNOWN else (karyotype, None)}
    metrics |= {f"{chromosome.lower()}_copies": (spread(number, share), None) for chromosome, number in copies.items()}
    write("metrics.json", {"schema_version": 1, "metrics": [{"metric": metric, "value": value, "reason": why}
                                                            for metric, (value, why) in metrics.items()]})


class Copies(NamedTuple):
    """The copies of a chromosome: the median of its bins, and their low and high quantile."""

    copies: float | None = None
    low_copies: float | None = None
    high_copies: float | None = None

    @classmethod
    def of(cls, bins, two_copies, share):
        return cls(*(round(2 * quantile(bins, at) / two_copies, 3) for at in (0.5, share, 1 - share)))


def bin_depths(path, size):
    """The mean depth of each bin, by chromosome. Neighboring windows form a bin of about `size` bases, however far apart they lie."""
    windows = defaultdict(list)
    with gzip.open(path, "rt") as lines:
        for line in lines:
            chromosome, start, end, *_, depth = line.split()
            windows[chromosome].append((int(end) - int(start), float(depth)))
    return {chromosome: join(found, size) for chromosome, found in windows.items()}


def join(windows, size):
    total = sum(length for length, _ in windows)
    number = max(1, round(total / size))
    bins, position = defaultdict(list), 0
    for length, depth in windows:
        # The middle of a window decides, so all bins have about the same number of bases.
        bins[int((position + length / 2) * number / total)].append((length, depth))
        position += length
    return [sum(length * depth for length, depth in found) / sum(length for length, _ in found) for found in bins.values()]


def quantile(values, share):
    """The value at a share of the sorted values, interpolated between two neighbors."""
    ordered = sorted(values)
    position = share * (len(ordered) - 1)
    before = int(position)
    after = min(before + 1, len(ordered) - 1)
    return ordered[before] + (position - before) * (ordered[after] - ordered[before])


def why_nothing_is_known(parameters, missing, two_copies):
    if parameters["not_measured"]:
        return parameters["not_measured"]
    if missing:
        return f"There are no windows on {', '.join(missing)}."
    if two_copies < parameters["min_autosome_depth"]:
        return f"The median depth of the autosomes is {two_copies}, below {parameters['min_autosome_depth']}."
    return None


def round_copies(copies, max_deviation, share):
    """The whole number of copies of each clear chromosome, and a sentence about each of the others."""
    whole, unclear = {}, {}
    for chromosome, found in copies.items():
        nearest = round(found.copies)
        in_bins = f"The copies in its bins: {spread(found, share)}."
        if abs(found.copies - nearest) > max_deviation:
            unclear[chromosome] = f"{chromosome} has {found.copies:g} copies, which is not near a whole number. {in_bins}"
        elif max(abs(found.low_copies - nearest), abs(found.high_copies - nearest)) >= 0.5:  # It is nearer to another whole number.
            unclear[chromosome] = f"A part of {chromosome} differs from the rest. {in_bins}"
        elif chromosome == "chrX" and nearest == 0:
            unclear[chromosome] = "There is no copy of chrX, which is not plausible."
        else:
            whole[chromosome] = nearest
    return whole, unclear


def spread(found, share):
    return f"median {found.copies:g}, {100 * share:g}% quantile {found.low_copies:g}, {100 - 100 * share:g}% quantile {found.high_copies:g}"


def describe(whole):
    """The karyotype in the style of ISCN: the number of chromosomes, the sex chromosomes, and the other gains and losses."""
    changes = [f"{'+' if whole[chromosome] > 2 else '-'}{chromosome.removeprefix('chr')}"
               for chromosome in AUTOSOMES for _ in range(abs(whole[chromosome] - 2))]
    return ",".join([str(sum(whole.values())), "X" * whole["chrX"] + "Y" * whole["chrY"], *changes])


def write(path, document):
    Path(path).write_text(json.dumps(document, indent=2) + "\n")


if __name__ == "__main__":
    main()
