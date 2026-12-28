"""Write invented scores of three arms. Every number is invented. Write the files of the example again with

    python3 make_scores.py
"""

import gzip
import json
from collections import Counter
from pathlib import Path

WINDOW = 100_000
RESULTS = {"found": "truth_tp", "missed": "truth_fn", "true": "calls_tp", "false": "calls_fp"}
HAPPY = {"found": "TP", "missed": "FN", "true": "TP", "false": "FP"}  # The words of hap.py
SCORERS = {"happy": "hap.py with vcfeval", "truvari": "truvari"}
ORIGIN = {"depth": 30.0, "seed": 1, "runs": [{"run_id": "invented", "basecall_model": "invented", "modified_base_model": "invented"}], "pipeline": "invented",
          "science_profile_sha256": "0" * 64, "campaign_sha256": "1" * 64}
COUNTS = "truth_tp", "truth_fn", "calls_tp", "calls_fp"


def places(result, windows, number=1, kind="SNP", strata="", length=0, chromosome="chr1"):
    """The same number of variants with one result in every window."""
    return [(result, chromosome, window * WINDOW + 100 * index, kind, length, strata) for window in windows for index in range(number)]


def found_and_missed(windows, number, missed, **variant):
    """The variants of the truth, of which some windows miss some, and as many true calls as found variants. `missed` has a number for each such window."""
    events = []
    for window in windows:
        lost = missed.get(window, 0)
        for result, count in (("found", number - lost), ("true", number - lost), ("missed", lost)):
            events += places(result, [window], count, **variant)
    return events


def vcf(events):
    """The annotated VCF of hap.py. A variant has a decision for the truth, for the calls, or for both."""
    lines = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\tQUERY"]
    for result, chromosome, start, kind, _, strata in events:
        side = f"0/1:{HAPPY[result]}:{kind}"
        samples = (side, ".:.:NOCALL") if result in ("found", "missed") else (".:.:NOCALL", side)
        lines.append("\t".join([chromosome, str(start + 1), ".", "A", "C", ".", ".", f"BS=1;Regions=CONF{f',{strata}' if strata else ''}", "GT:BD:BVT", *samples]))
    return "\n".join([*lines, ""])


def table(events):
    """The table of events of Truvari."""
    lines = ["side\tresult\trefined\tgenotype\tchromosome\tstart\tend\ttype\tlength\tid\tcalled_as\tstrata"]
    for number, (result, chromosome, start, kind, length, strata) in enumerate(events):
        side = "truth" if result in ("found", "missed") else "calls"
        lines.append("\t".join(map(str, [side, result, "no", ".", chromosome, start, start + length, kind, length, number, ".", strata or "."])))
    return "\n".join([*lines, ""])


def scores(name, events, strata=(), types=("SNP",), sizes=None, **fields):
    """The files of a callset, by their path. `name` has its genome, arm, stage, and scorer. `sizes` has the first and the last length of each row."""
    genome, arm, stage, scorer = name.split("/")
    counts = Counter()
    for result, _, _, kind, length, regions in events:
        for stratum in ["all", *filter(None, regions.split(","))]:
            counts[stratum, kind, "all", RESULTS[result]] += 1
            counts.update((stratum, kind, size, RESULTS[result]) for size, (first, last) in (sizes or {}).items() if first <= length <= last)
    rows = [{"stratum": stratum, "type": kind, **({"size": size} if sizes else {}), **{count: counts[stratum, kind, size, count] for count in COUNTS}}
            for stratum in ["all", *strata] for kind in types for size in ["all", *(sizes or {})]]
    document = {"schema_version": 2, "genome": genome, "purpose": "fit", "origin": ORIGIN, "callset": f"{genome}.{arm}.{stage}", "truth": "invented",
                "truth_chromosomes": ["chr1"], "scorer": SCORERS[scorer],
                "rows": rows, "limitations": ["These scores are invented."]} | fields
    return {f"scores/{name}/scores.json": json.dumps(document, indent=1) + "\n", f"scores/{name}/places.gz": packed((table if sizes else vcf)(events))}


def packed(text):
    return gzip.compress(text.encode(), mtime=0)


def small(lost, false=()):
    """Four SNPs in each of 400 windows. In the first 100, they are in repeats. An arm misses one in each window of `lost`."""
    lost = set(lost)
    return [event for windows, strata in ((range(100), "repeats"), (range(100, 400), ""))
            for event in found_and_missed(windows, 4, dict.fromkeys(lost.intersection(windows), 1), strata=strata) + places("false", set(false).intersection(windows), strata=strata)]


SIZES = {"50-99": (50, 99), "100+": (100, 10 ** 9)}


def large(lost):
    """One deletion of 60 bases in each of 80 windows, and one of 500 bases in each of 60 others."""
    return [event for windows, length in ((range(80), 60), (range(80, 140), 500))
            for event in found_and_missed(windows, 1, dict.fromkeys(set(lost).intersection(windows), 1), kind="DEL", length=length)]


def example():
    """A1 finds 20 more SNPs in repeats than A3, and as many as A3 elsewhere. A2 finds fewer. HG002 is the only genome with large variants."""
    files = {"genome.fa.fai": "chr1\t40000000\t6\t60\t61\nchrM\t16569\t40000100\t60\t61\n"}
    for genome in ("HG001", "HG002"):
        for arm, lost in (("A1", range(10)), ("A2", range(60)), ("A3", range(20))):
            files |= scores(f"{genome}/{arm}/resolve_pass/happy", small([*lost, 200, 201], false=(5, 250)), strata=["repeats"])
    for arm, lost in (("A1", range(4)), ("A2", range(40)), ("A3", range(4))):
        files |= scores(f"HG002/{arm}/resolve_pass/truvari", large(lost), types=["DEL"], sizes=SIZES)
    return files


if __name__ == "__main__":
    for name, content in example().items():
        path = Path(__file__).parent / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content if isinstance(content, bytes) else content.encode())
