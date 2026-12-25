"""Count the errors that each two callsets have in common."""

import bisect
import collections
import csv
import gzip
import itertools
import json
import sys

# What the scores of all callsets must have in common. The last two are the limits on the length for small and for large variants.
SAME = "genome", "truth", "scorer", "min_sv_length", "min_length"
COUNTS = ("truth", "missed_first", "missed_second", "missed_both", "missed_both_expected", "missed_ratio", "found_both", "false_first", "false_second",
          "false_first_shared", "false_second_shared", "false_first_near", "false_second_near", "false_if_both")


class Callset:
    """The errors of one callset. `folder` has its table and its scores."""

    def __init__(self, name, error_mode, folder):
        self.name, self.error_mode = name, error_mode
        with open(f"{folder}/scores.json") as stream:
            self.scores = json.load(stream)
        self.truth = {(row["stratum"], row["type"]): row["truth_tp"] + row["truth_fn"] for row in self.scores["rows"] if row.get("size", "all") == "all"}
        self.missed, self.false = [], []
        with gzip.open(f"{folder}/events.tsv.gz", "rt") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                if row["result"] == "missed":
                    self.missed.append(row)
                elif row["result"] == "false":
                    self.false.append(row | {name: int(row[name]) for name in ("start", "end", "length")})
        self.by_chromosome = {}
        for call in sorted(self.false, key=lambda call: call["start"]):
            self.by_chromosome.setdefault(call["chromosome"], []).append(call)
        # A long call can reach over many later ones. This is the last end of all calls up to each one.
        self.reach = {chromosome: [*itertools.accumulate((call["end"] for call in calls), max)] for chromosome, calls in self.by_chromosome.items()}

    def is_about_the_same_truth_as(self, other):
        return self.truth == other.truth and all(self.scores.get(name) == other.scores.get(name) for name in SAME)

    def false_near(self, call, max_distance):
        calls = self.by_chromosome.get(call["chromosome"], [])
        index = bisect.bisect_right(calls, call["end"] + max_distance, key=lambda other: other["start"])
        while index and self.reach[call["chromosome"]][index - 1] >= call["start"] - max_distance:
            index -= 1
            if calls[index]["end"] >= call["start"] - max_distance:
                yield calls[index]


def same_event(one, other, max_distance, min_similarity):
    """Whether two false calls claim the same change."""
    if ">" in one["id"]:  # A small variant. It has several alleles if no copy has the reference.
        return not set(one["id"].split("+")).isdisjoint(other["id"].split("+"))
    shorter, longer = sorted((one["length"], other["length"]))
    if one["type"] != other["type"] or shorter < min_similarity * longer:
        return False
    common = min(one["end"], other["end"]) - max(one["start"], other["start"])
    return abs(one["start"] - other["start"]) <= max_distance or common >= min_similarity * longer


def groups(event):
    """The rows in which an event counts."""
    strata = [] if event["strata"] == "." else event["strata"].split(",")
    return [(stratum, event["type"]) for stratum in ("all", *strata)]


def compare(first, second, max_distance, min_similarity):
    """Count the errors of two callsets by stratum and type."""
    counts = collections.defaultdict(collections.Counter)

    def count(events, name):
        for event in events:
            for group in groups(event):
                counts[group][name] += 1

    also_missed = {event["id"] for event in second.missed}
    count(first.missed, "missed_first")
    count(second.missed, "missed_second")
    count((event for event in first.missed if event["id"] in also_missed), "missed_both")
    for name, one, other in (("false_first", first, second), ("false_second", second, first)):
        for call in one.false:
            count([call], name)
            near = [*other.false_near(call, max_distance)]
            if near:
                count([call], f"{name}_near")
            if any(same_event(call, another, max_distance, min_similarity) for another in near):
                count([call], f"{name}_shared")
    return [row(*group, truth, counts[group]) for group, truth in first.truth.items()]


def row(stratum, kind, truth, counts):
    expected = counts["missed_first"] * counts["missed_second"] / truth if truth else 0
    found = truth - counts["missed_first"] - counts["missed_second"] + counts["missed_both"]
    # Two calls of one callset can be the same event as one of the other. The larger number hides no error.
    shared = max(counts["false_first_shared"], counts["false_second_shared"])
    values = {name: counts[name] for name in COUNTS} | {
        "truth": truth,
        "missed_both_expected": round(expected, 3),
        "missed_ratio": ratio(counts["missed_both"], expected, "At least one callset misses nothing here."),
        "found_both": found,
        "false_if_both": ratio(shared, found + shared, "No event is in both callsets here."),
    }
    return {"stratum": stratum, "type": kind, **values}


def ratio(part, whole, reason):
    return {"value": round(part / whole, 6), "reason": None} if whole else {"value": None, "reason": reason}


def write_table(pairs):
    """Write the rows of all pairs in one table for a person."""
    with open("overlap.tsv", "w", newline="") as stream:
        table = csv.writer(stream, delimiter="\t", lineterminator="\n")
        table.writerow(["first", "second", "tiers_assume", "stratum", "type", *COUNTS])
        for pair in pairs:
            for values in pair["rows"]:
                plain = {name: value["value"] if isinstance(value, dict) else value for name, value in values.items()}
                table.writerow([pair["first"], pair["second"], pair["tiers_assume"], *plain.values()])


def main():
    options = json.loads(sys.argv[1])
    callsets = [Callset(name, error_mode, str(number)) for number, (name, error_mode) in enumerate(options["callsets"])]
    first = callsets[0]
    for other in callsets[1:]:
        if not other.is_about_the_same_truth_as(first):
            sys.exit(f"{first.name} and {other.name} were not scored against the same truth in the same way.")
    pairs = [{
        "first": one.name, "second": other.name, "error_modes": [one.error_mode, other.error_mode],
        "tiers_assume": "shared" if one.error_mode == other.error_mode else "independent",
        "rows": compare(one, other, options["max_distance"], options["min_similarity"]),
    } for one, other in itertools.combinations(callsets, 2)]
    with open("overlap.json", "w") as stream:
        json.dump({"schema_version": 1, **{name: first.scores[name] for name in ("genome", "purpose", "truth", "scorer")},
                   "max_distance": options["max_distance"], "pairs": pairs, "limitations": options["limitations"]}, stream, indent=2)
        stream.write("\n")
    write_table(pairs)


if __name__ == "__main__":
    main()
