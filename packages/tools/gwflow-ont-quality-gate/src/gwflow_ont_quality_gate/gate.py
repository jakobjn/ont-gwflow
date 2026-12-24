"""Fail if a verdict says stop. The gate Task carries this text in its command, so it uses only the standard library."""

import json
import sys
from pathlib import Path


def main():
    verdict = json.loads(Path("verdict.json").read_text())
    outcome = overall(verdict["checks"])
    if verdict["schema_version"] != 1 or verdict["outcome"] != outcome:
        sys.exit("The verdict is damaged, or has another format than this gate reads")
    if outcome != "stop":
        print(*(describe(check) for check in verdict["checks"] if check["outcome"] != "pass"), sep="\n")
        Path("passed.txt").write_text(f"{outcome}\n")
        return
    sys.exit("\n".join([
        f"QUALITY STOP: Sample {verdict['sample']} did not pass the {verdict['gate']} gate. This is a decision about the sample, "
        "and not a technical failure.",
        *(describe(check) for check in verdict["checks"] if check["outcome"] == "stop"),
        "The verdict among the results of the sample lists every check. Another attempt with the same data ends the same way.",
        "If the sample cannot be saved, mark it as closed in the run manifest."]))


def overall(checks):
    """The worst outcome. A check that was not assessed counts as a flag."""
    outcomes = {check["outcome"] for check in checks}
    if "stop" in outcomes:
        return "stop"
    return "pass" if outcomes == {"pass"} else "flag"


def describe(check):
    metric, threshold = check["metric"], check["threshold"]
    if check["outcome"] == "not_assessed":
        return f"- {metric} was not assessed. {check['reason']} {check['action']}"
    limits = [f"{name.replace('_', ' ')} {value}" for name, value in threshold.items() if name.endswith(("_below", "_above"))]
    if "expected" in threshold:
        limits.append(f"expected {' or '.join(threshold['expected'])}")
    if check["provisional"]:
        limits.append("provisional")
    return " ".join(filter(None, [f"- {metric} is {check['value']} ({', '.join(limits)}).", check["reason"], check["action"]]))


if __name__ == "__main__":
    main()
