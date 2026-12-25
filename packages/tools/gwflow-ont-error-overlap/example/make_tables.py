"""Write invented tables of errors, with the scores that belong to them. Write the files of the example again with

    python3 make_tables.py
"""

import csv
import gzip
import io
import json
from pathlib import Path

COLUMNS = "side", "result", "chromosome", "start", "end", "type", "length", "id", "strata"


def small(side, position, change, kind="SNP", strata="."):
    """An error of a small callset. `change` has the alleles, such as A>C, or A>C+A>G for a variant with two. The position counts from 0."""
    chromosome, _, start = position.rpartition(":")
    name = "+".join(f"{position}:{allele}" for allele in change.split("+"))
    return [side, "missed" if side == "truth" else "false", chromosome, start, int(start) + 1, kind, 0, name, strata]


def missed(kind, numbers, strata="."):
    """Variants that a callset lacks. The same number is the same variant of the truth."""
    return [["truth", "missed", "chr1", number * 10_000, number * 10_000 + 60, kind, 60, f"{kind}-{number}", strata] for number in numbers]


def false(kind, start, end, length=None, chromosome="chr1", strata="."):
    """A false call of a structural variant."""
    return ["calls", "false", chromosome, start, end, kind, length or end - start, f"{chromosome}:{start}:{kind}", strata]


def table(rows):
    text = io.StringIO()
    writer = csv.writer(text, delimiter="\t", lineterminator="\n")
    writer.writerows([COLUMNS, *rows])
    return gzip.compress(text.getvalue().encode(), mtime=0)


def scores(rows, truth, **document):
    """The scores of a callset, from its errors and the number of variants in the truth, by stratum and type."""
    counted = []
    for (stratum, kind), number in truth.items():
        lost = sum(row[0] == "truth" and row[1] == "missed" and row[5] == kind and (stratum == "all" or stratum in row[8].split(",")) for row in rows)
        counted.append({"stratum": stratum, "type": kind, "size": "all", "truth_tp": number - lost, "truth_fn": lost})
    return json.dumps({"schema_version": 1, "genome": "HG002", "purpose": "fit", "truth": "invented", **document, "rows": counted}, indent=2) + "\n"


SMALL_TRUTH = {("all", "SNP"): 100, ("all", "INDEL"): 10, ("repeats", "SNP"): 8, ("repeats", "INDEL"): 0}
SMALL = {
    "deepvariant": [
        # 20 missed variants, of which the first 4 are in repeats.
        *(small("truth", f"chr1:{number * 1000}", "A>C", strata="repeats" if number <= 4 else ".") for number in range(1, 21)),
        small("truth", "chr1:500000", "AT>", "INDEL"),
        small("calls", "chr2:1000", "A>C", strata="repeats"),  # The same as that of longcallD
        small("calls", "chr2:2000", "A>C"),  # longcallD has another one 30 bases beside it.
        small("calls", "chr2:3000", "A>C+A>G"),  # longcallD has one of the two.
        small("calls", "chr2:4000", "A>C"),  # Only here. longcallD has the same on another chromosome.
        small("calls", "chr2:5000", "A>C"),  # Only here. Between it and that of longcallD, there are 51 bases.
        small("calls", "chr2:6000", ">T", "INDEL"),  # longcallD has a longer one at the same place.
    ],
    "longcalld": [
        # 10 missed variants, of which 5 are also missed above. Of those, 2 are in repeats.
        *(small("truth", f"chr1:{number * 1000}", "A>C", strata="repeats" if number <= 4 else ".") for number in (3, 4, 5, 6, 7, 31, 32, 33, 34, 35)),
        small("calls", "chr2:1000", "A>C", strata="repeats"),
        small("calls", "chr2:2030", "A>G"),
        small("calls", "chr2:3000", "A>G"),
        small("calls", "chr3:4000", "A>C"),
        small("calls", "chr2:5052", "A>G"),
        small("calls", "chr2:6000", ">TT", "INDEL"),
    ],
}
SV_TRUTH = {("all", "DEL"): 50, ("all", "INS"): 40}
SVS = {
    "sniffles2": [
        *missed("DEL", range(1, 11)), *missed("INS", range(1, 9)),
        ["truth", "found", "chr1", 1, 61, "DEL", 60, "DEL-11", "."], ["calls", "true", "chr1", 1, 61, "DEL", 60, "chr1:1:DEL", "."],
        false("DEL", 1_000_000, 1_000_300),  # That of SVPG starts 500 bases after it, and is a little longer.
        false("DEL", 2_000_000, 2_010_000),  # That of SVPG starts 600 bases after it, and they have 8400 bases in common.
        false("INS", 3_000_000, 3_000_000, 300),  # That of SVPG is much shorter.
        false("INS", 4_000_000, 4_000_000, 100),  # SVPG has a deletion there.
        false("DEL", 5_000_000, 5_000_100),  # That of SVPG starts 501 bases after its end.
        false("DEL", 6_000_000, 6_100_000),  # That of SVPG is a small one inside it.
        false("DEL", 8_090_000, 8_090_100),  # A long one of SVPG reaches over it, and a short one of SVPG starts between the two starts.
        ["calls", "outside_confident", "chr1", 7_000_000, 7_000_100, "DEL", 100, "chr1:7000000:DEL", "."],  # Not judged, although SVPG has it
    ],
    "svpg": [
        *missed("DEL", range(1, 11)), *missed("INS", range(7, 12)),
        false("DEL", 1_000_400, 1_000_700),  # Both are the same event as the one of Sniffles2.
        false("DEL", 1_000_500, 1_000_820),
        false("DEL", 2_000_600, 2_009_000),
        false("INS", 3_000_100, 3_000_100, 100),
        false("DEL", 4_000_050, 4_000_150),
        false("DEL", 5_000_601, 5_000_701),
        false("DEL", 6_050_000, 6_050_100),
        false("DEL", 7_000_000, 7_000_100),
        false("DEL", 8_000_000, 8_100_000),
        false("DEL", 8_050_000, 8_050_100),
    ],
    # It has no errors at all.
    "longcalld": [],
}
GROUPS = {"small": (SMALL, SMALL_TRUTH, {"scorer": "hap.py with vcfeval", "unit": "variants"}), "svs": (SVS, SV_TRUTH, {"scorer": "truvari", "min_length": 50})}


def example_files():
    for group, (tables, truth, document) in GROUPS.items():
        for caller, rows in tables.items():
            yield f"{group}/{caller}.tsv.gz", table(rows)
            yield f"{group}/{caller}.json", scores(rows, truth, callset=f"HG002.{caller}", **document)


if __name__ == "__main__":
    for name, content in example_files():
        path = Path(__file__).parent / name
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(content if isinstance(content, bytes) else content.encode())
