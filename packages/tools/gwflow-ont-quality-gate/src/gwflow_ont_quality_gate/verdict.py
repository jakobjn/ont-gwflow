"""Judge the metrics of a sample. The verdict Task carries this text in its command, so it uses only the standard library.

Usage: verdict.py REQUEST, where REQUEST is a JSON object. The metrics are in metrics_0.json and so on in the work directory.
Other users can often read job logs, so no message shows a value.
"""

import json
import math
import sys
from pathlib import Path

LIMITS = "stop_below", "flag_below", "flag_above", "stop_above"
NOT_ASSESSED = "Supply what the check needs, or replace it with another check before the results are used."


def main():
    request = json.loads(sys.argv[1])
    measured = measurements(request["documents"], request["not_measured"])
    rules = request["rules"]
    if missing := [metric for metric in rules if metric not in measured]:
        sys.exit(f"There is no metric {missing[0]}, and no reason why it was not measured")
    checks = [judge(metric, rule, *measured[metric]) for metric, rule in rules.items()]
    verdict = {
        "schema_version": 1, "sample": request["sample"], "gate": request["gate"],
        "outcome": overall(checks),
        "checks": checks,
        "information": [{"metric": metric, "value": value, "reason": reason}
                        for metric, (value, reason) in measured.items() if metric not in rules],
        "limitations": request["limitations"],
    }
    Path("verdict.json").write_text(json.dumps(verdict, indent=2, allow_nan=False) + "\n")


def measurements(documents, not_measured):
    """The value of every metric with None, or None with the reason."""
    measured = {metric: (None, reason) for metric, reason in not_measured.items()}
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


def judge(metric, rule, value, reason):
    threshold = {name: rule[name] for name in (*LIMITS, "expected", "otherwise") if rule[name] is not None}
    if value is None:
        outcome = "not_assessed"
    elif "expected" in threshold:
        if type(value) is not str:
            sys.exit(f"The metric {metric} is not a text, as its rule needs")
        outcome = "pass" if value in threshold["expected"] else rule["otherwise"]
    else:
        if type(value) not in (int, float) or not math.isfinite(value):
            sys.exit(f"The metric {metric} is not a finite number, as its rule needs")
        outcome = next((name for name in ("stop", "flag") if beyond(threshold, name, value)), "pass")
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
