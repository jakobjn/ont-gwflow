"""Judge the metrics of a sample. The verdict Task carries this text in its command, so it uses only the standard library.

Usage: verdict.py REQUEST, where REQUEST is a JSON object. The metrics are in metrics_0.json and so on in the work directory.
"""

import json
import math
import os
import sys
from pathlib import Path

LIMITS = "stop_below", "flag_below", "flag_above", "stop_above"
NOT_ASSESSED = "Supply what the check needs, or replace it with another check before the results are used."


def main():
    request = json.loads(sys.argv[1])
    stated = json.loads(Path("stated.json").read_text())["identity"] if request["stated"] else {}
    measured = measurements(request["documents"], request["not_assessed"])
    rules = request["rules"]
    checks = {}
    # A check that depends on another one comes after it.
    for metric in sorted(rules, key=lambda metric: bool(rules[metric]["stop_unless_passed"])):
        if metric not in measured:
            sys.exit(f"There is no metric {metric}, and no reason why it was not assessed")
        checks[metric] = judge(metric, rules[metric], *measured[metric], stated, checks)
    verdict = {
        "schema_version": 1, "sample": request["sample"], "gate": request["gate"],
        "outcome": overall(checks.values()),
        "checks": [checks[metric] for metric in rules],
        "information": [{"metric": metric, "value": value, "reason": reason}
                        for metric, (value, reason) in measured.items() if metric not in rules],
    }
    # The verdict can hold what the referral states, so it is closed to other users.
    with open("verdict.json", "x", opener=lambda name, flags: os.open(name, flags, 0o660)) as stream:
        stream.write(json.dumps(verdict, indent=2, allow_nan=False) + "\n")


def measurements(documents, not_assessed):
    """The value of every metric with None, or None with the reason."""
    measured = {metric: (None, reason) for metric, reason in not_assessed.items()}
    for number in range(documents):
        document = json.loads(Path(f"metrics_{number}.json").read_text())
        if document["schema_version"] != 1:
            sys.exit(f"The metrics have schema version {document['schema_version']}, not 1")
        for entry in document["metrics"]:
            metric, value, reason = entry["metric"], entry["value"], entry["reason"]
            if metric in measured:
                sys.exit(f"The metrics state {metric} twice")
            if value is None and not reason:
                sys.exit(f"The metric {metric} has neither a value nor a reason")
            measured[metric] = value, reason
    return measured


def judge(metric, rule, value, reason, stated, earlier):
    threshold = {name: rule[name] for name in (*LIMITS, "expected", "otherwise", "stop_unless_passed") if rule[name] is not None}
    if rule["stated"]:
        known = stated[rule["stated"]]
        threshold["expected"] = [] if known == "unknown" else [known]
        if known == "unknown":
            reason = reason or "The referral does not state what to expect."
    if value is None or threshold.get("expected") == []:
        outcome = "not_assessed"
    elif "expected" in threshold:
        if type(value) is not str:
            sys.exit(f"The metric {metric} is {value!r}, but its rule needs a text")
        outcome = "pass" if value in threshold["expected"] else rule["otherwise"]
    else:
        if type(value) not in (int, float) or not math.isfinite(value):
            sys.exit(f"The metric {metric} is {value!r}, but its rule needs a number")
        outcome = next((name for name in ("stop", "flag") if beyond(threshold, name, value)), "pass")
    needed = rule["stop_unless_passed"]
    if outcome == "flag" and needed and earlier[needed]["outcome"] != "pass":
        outcome = "stop"
        reason = f"This is a stop, and not a flag, because the check of {needed} did not pass."
    action = {"pass": None, "not_assessed": NOT_ASSESSED}.get(outcome, rule["action"])
    return {"metric": metric, "value": value, "threshold": threshold, "provisional": rule["provisional"],
            "outcome": outcome, "reason": reason, "action": action}


def overall(checks):
    """The worst outcome. A check that was not assessed counts as a flag."""
    outcomes = {check["outcome"] for check in checks}
    if "stop" in outcomes:
        return "stop"
    return "pass" if outcomes == {"pass"} else "flag"


def beyond(threshold, name, value):
    return value < threshold.get(f"{name}_below", -math.inf) or value > threshold.get(f"{name}_above", math.inf)


if __name__ == "__main__":
    main()
