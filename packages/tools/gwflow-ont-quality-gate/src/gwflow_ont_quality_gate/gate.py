"""Fail if a verdict says stop. The gate Task carries this text in its command, so it uses only the standard library.

Usage: gate.py open|private. Other users can often read job logs. So a message never shows a text, such as a karyotype, or a
reason, which can repeat one. A private gate names no check either. The retained verdict has them all.
"""

import json
import sys
from pathlib import Path

DETAILS = "The file verdict.json among the results of the sample has the values and the reasons of all checks."


def main():
    verdict = json.loads(Path("verdict.json").read_text())
    outcome = overall(verdict["checks"])
    if verdict["schema_version"] != 1 or verdict["outcome"] != outcome:
        sys.exit("The verdict is damaged, or has another format than this gate reads")
    shown = [] if sys.argv[1] == "private" else verdict["checks"]
    if outcome != "stop":
        print(*(describe(check) for check in shown if check["outcome"] != "pass"), DETAILS, sep="\n")
        Path("passed.txt").write_text(f"{outcome}\n")
        return
    sys.exit("\n".join([
        f"QUALITY STOP: Sample {verdict['sample']} did not pass the {verdict['gate']} gate. This is a decision about the sample, "
        "and not a technical failure.",
        *(describe(check) for check in shown if check["outcome"] == "stop"),
        DETAILS,
        "Another attempt with the same data ends the same way. If the sample cannot be saved, mark it as closed in the run manifest."]))


def overall(checks):
    """The worst outcome. A check that was not assessed counts as a flag."""
    outcomes = {check["outcome"] for check in checks}
    if "stop" in outcomes:
        return "stop"
    return "pass" if outcomes == {"pass"} else "flag"


def describe(check):
    outcome = check["outcome"].replace("_", " ")
    if outcome != "not assessed" and "expected" not in check["threshold"]:
        limits = [f"{name.replace('_', ' ')} {value}" for name, value in check["threshold"].items()]
        if check["provisional"]:
            limits.append("provisional")
        outcome = f"{outcome} at {check['value']} ({', '.join(limits)})"
    return f"- {check['metric']}: {outcome}. {check['action']}"


if __name__ == "__main__":
    main()
