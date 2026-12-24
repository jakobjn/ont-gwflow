"""Combine the read metrics of a sample's runs, and compare them with its alignment.

The Task carries this text in its command, so it uses only the standard library. Usage: combine.py NUMBER_OF_RUNS.
It reads run_0.json and so on, and flagstat.json, and writes metrics.json.
"""

import json
import sys
from collections import Counter
from pathlib import Path


def main():
    lengths, qualities, reads = Counter(), Counter(), 0  # Bases by length, and reads by quality
    for number in range(int(sys.argv[1])):
        metrics = load(f"run_{number}.json")
        if metrics["schema_version"] != 1:
            sys.exit(f"The read metrics have schema version {metrics['schema_version']}, not 1")
        kept = metrics["after_filter"]
        reads += kept["reads"]
        lengths.update({step["from"]: step["bases"] for step in kept["by_length"]})
        qualities.update({step["from"]: step["reads"] for step in kept["by_quality"]})
    counts = load("flagstat.json").values()  # For the reads that passed and failed the sequencer's filter
    found = {
        "read_n50": halfway(lengths),
        "median_read_quality": halfway(qualities),
        "yield_bases": lengths.total(),
        "reads": reads,
        "aligned_reads": sum(count["primary mapped"] for count in counts),
        "missing_reads": reads - sum(count["primary"] for count in counts),
    }
    document = {"schema_version": 1, "metrics": [{"metric": metric, "value": value, "reason": None} for metric, value in found.items()]}
    Path("metrics.json").write_text(json.dumps(document, indent=2) + "\n")


def load(path):
    return json.loads(Path(path).read_text())


def halfway(weights):
    """The greatest value for which the values from there up hold half of the total weight, or 0 without values."""
    half, reached = weights.total() / 2, 0
    for value in sorted(weights, reverse=True):
        reached += weights[value]
        if reached >= half:
            return value
    return 0


if __name__ == "__main__":
    main()
