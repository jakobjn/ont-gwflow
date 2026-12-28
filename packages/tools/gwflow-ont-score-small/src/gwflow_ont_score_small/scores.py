"""Write the scores document from the counts of hap.py's own report.

A Task runs the text of this file with the Python of its image, so it uses only the standard library.
"""

import collections
import csv
import gzip
import json
import os
import re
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


ERROR_COLUMNS = "side", "result", "genotype", "chromosome", "start", "end", "type", "length", "id", "strata"


def errors(path, strata):
    """The missed variants and the false calls in the annotated VCF of hap.py. A wrong genotype is both."""
    with gzip.open(path, "rt") as lines:
        for line in lines:
            if line.startswith("#"):
                continue
            chromosome, position, _, ref, alts, _, _, info, keys, truth, calls = line.rstrip("\n").split("\t")
            info = dict(item.partition("=")[::2] for item in info.split(";"))
            regions = info.get("Regions", "").split(",")
            for side, result, decision, values in (("truth", "missed", "FN", truth), ("calls", "false", "FP", calls)):
                sample = dict(zip(keys.split(":"), values.split(":")))
                if sample["BD"] != decision:
                    continue
                numbers = {int(number) for number in re.split("[/|]", sample["GT"]) if number not in (".", "0")}
                alleles = sorted(changed_bases(int(position) - 1, ref, alts.split(",")[number - 1]) for number in numbers)
                yield {
                    "side": side, "result": result, "genotype": "wrong" if sample["BK"] == "am" else ".", "chromosome": chromosome,
                    "start": min(start for start, _, _ in alleles), "end": max(start + len(old) for start, old, _ in alleles),
                    "type": sample["BVT"], "length": max(abs(len(new) - len(old)) for _, old, new in alleles),
                    # A variant with two alternative alleles is one variant.
                    "id": "+".join(f"{chromosome}:{start}:{old}>{new}" for start, old, new in alleles),
                    "strata": [name for name in strata if name in regions],
                }


def changed_bases(start, ref, alt):
    """An allele without the bases that it shares with the reference at its ends. The position counts from 0."""
    after = len(os.path.commonprefix([ref[::-1], alt[::-1]]))
    ref, alt = ref[:len(ref) - after], alt[:len(alt) - after]
    before = len(os.path.commonprefix([ref, alt]))
    return start + before, ref[before:], alt[before:]


def write_errors(found, rows):
    """Write one line for each error, and make sure that they are those that the scores count."""
    counts = collections.Counter()
    with gzip.open("errors.tsv.gz", "wt") as stream:
        table = csv.DictWriter(stream, ERROR_COLUMNS, delimiter="\t", lineterminator="\n")
        table.writeheader()
        for error in found:
            counts.update((stratum, error["type"], error["result"]) for stratum in ("all", *error["strata"]))
            table.writerow(error | {"strata": ",".join(error["strata"]) or "."})
    for row in rows:
        group = row["stratum"], row["type"]
        if (row["truth_fn"], row["calls_fp"]) != (counts[*group, "missed"], counts[*group, "false"]):
            sys.exit(f"The errors in the annotated VCF are not those that hap.py counted in {row['stratum']}, {row['type']}.")


def size(path):
    """The bases of a BED file whose regions do not overlap."""
    with open(path) as lines:
        return sum(int(end) - int(start) for _, start, end in (line.split() for line in lines))


def chromosomes(path):
    """The chromosomes of a BED file, in its order."""
    with open(path) as lines:
        return list(dict.fromkeys(line.split("\t", 1)[0] for line in lines))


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


def main(document, strata, report, annotated):
    document, strata = json.loads(document), json.loads(strata)
    document["truth_chromosomes"] = chromosomes("regions.bed")
    document["input"] = {}
    for side in ("truth", "calls"):
        with open(f"{side}.counts.json") as stream:
            document["input"][side] = json.load(stream)
    if document["unit"] == "alleles":  # Of vcfdist
        document["rows"] = list(rows(strata, reported(report), phase_dependent(annotated)))
    else:
        document["rows"] = list(rows(strata, reported(report), None))
        write_errors(errors(annotated, strata), document["rows"])
    with open("scores.json", "w") as stream:
        json.dump(document, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
