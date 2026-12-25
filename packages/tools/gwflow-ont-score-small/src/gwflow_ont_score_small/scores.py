"""Write the scores document from the counts of hap.py's own report.

A Task runs the text of this file with the Python of its image, so it uses only the standard library.
"""

import collections
import csv
import gzip
import json
import sys

TYPES = "SNP", "INDEL"
COLUMNS = {"truth_tp": "TRUTH.TP", "truth_fn": "TRUTH.FN", "calls_tp": "QUERY.TP", "calls_fp": "QUERY.FP",
           "wrong_genotype": "FP.gt", "outside_confident": "QUERY.UNK"}


def ratio(true, false, nothing):
    if true + false == 0:
        return {"value": None, "reason": nothing}
    return {"value": round(true / (true + false), 6), "reason": None}


def reported(path):
    """The rows of hap.py for all variants of a type that passed, by stratum and type. Its own ratios are ignored, because they are 0 where there is nothing to score."""
    with open(path) as stream:
        return {(row["Subset"], row["Type"]): row for row in csv.DictReader(stream)
                if (row["Filter"], row["Subtype"], row["Genotype"]) == ("PASS", "*", "*")}


def phase_dependent(path):
    """Count the errors of vcfdist that another phase could remove, by stratum and type.

    vcfdist compares whole haplotypes in a group of close variants. The variants of one phase set keep their relative phase, and vcfdist swaps the two
    haplotypes of a group when that fits better. So an error can come from the phase only if one side of its group has several phase sets, and
    the other side has something to compare with.
    """
    phase_sets, errors = collections.defaultdict(lambda: (set(), set())), []
    with gzip.open(path, "rt") as lines:
        for line in lines:
            if line.startswith("#"):
                continue
            chromosome, *_, info, keys, truth, calls = line.rstrip("\n").split("\t")
            strata = {"*"}.union(*(item[len("Regions="):].split(",") for item in info.split(";") if item.startswith("Regions=")))
            for side, values in enumerate((truth, calls)):
                sample = dict(zip(keys.split(":"), values.split(":")))
                if sample["BVT"] == "NOCALL":
                    continue
                group = chromosome, sample["SC"]
                phase_sets[group][side].add(sample["PS"])
                if sample["BD"] in ("FN", "FP"):
                    errors.append((group, side, sample["BVT"], strata))
    counts = collections.Counter()
    for group, side, kind, strata in errors:
        sides = phase_sets[group]
        # Homozygous variants have the phase set 0.
        if all(sides) and any(len(found - {"0", "."}) > 1 for found in sides):
            counts.update((stratum, kind, side) for stratum in strata)
    return counts


def size(path):
    """The bases of a BED file whose regions do not overlap."""
    with open(path) as lines:
        return sum(int(end) - int(start) for _, start, end in (line.split() for line in lines))


def rows(strata, report, phase):
    # For all regions together, hap.py adds the truth variants to the size once more.
    confident = size("regions.bed")
    for stratum in ["all", *strata]:
        subset = "*" if stratum == "all" else stratum
        found = [report[subset, kind] for kind in TYPES if (subset, kind) in report]
        if not found:
            sys.exit(f"The scorer reported nothing for the stratum {stratum}.")
        bases = confident if stratum == "all" else int(float(found[0]["Subset.IS_CONF.Size"]))
        for kind in TYPES:
            # A type that neither the truth nor the calls have is not in the report.
            row = report.get((subset, kind), dict.fromkeys(COLUMNS.values(), "0"))
            counts = {name: int(row[column]) for name, column in COLUMNS.items()}
            if phase is not None:
                counts |= {"wrong_genotype": None, "outside_confident": None}
            yield {
                "stratum": stratum, "type": kind, "confident_bases": bases, **counts,
                "phase_dependent_fn": None if phase is None else phase[subset, kind, 0],
                "phase_dependent_fp": None if phase is None else phase[subset, kind, 1],
                "recall": ratio(counts["truth_tp"], counts["truth_fn"], "no truth variants to score"),
                "precision": ratio(counts["calls_tp"], counts["calls_fp"], "no calls to score"),
            }


def main(document, strata, report, annotated=None):
    document = json.loads(document)
    document["input"] = {}
    for side in ("truth", "calls"):
        with open(f"{side}.counts.json") as stream:
            document["input"][side] = json.load(stream)
    document["rows"] = list(rows(json.loads(strata), reported(report), annotated and phase_dependent(annotated)))
    with open("scores.json", "w") as stream:
        json.dump(document, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
