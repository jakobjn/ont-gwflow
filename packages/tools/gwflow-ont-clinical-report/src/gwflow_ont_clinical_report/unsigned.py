"""Write a review record that lacks only what the reviewers add. The Task carries this text in its command, so it uses only the standard library.

Usage: unsigned.py REQUEST, where REQUEST is a JSON object. The results are in the directory results, by their names.
"""

import hashlib
import json
import sys
from pathlib import Path


def main():
    request = json.loads(sys.argv[1])
    checksums = {}
    for name in request["results"]:
        with Path("results", name).open("rb") as stream:
            checksums[name] = hashlib.file_digest(stream, "sha256").hexdigest()
    quality = [summary(json.loads(Path("results", name).read_text())) for name in request["verdicts"]]
    signature = dict.fromkeys(["name", "staff_id", "signed_on", "comment"], "")
    record = {"schema_version": 1, "sample": request["sample"], "sample_id": "", "runs": request["runs"], "release": request["release"],
              "results": checksums, "quality": quality, "candidates": [], "signatures": [signature, signature]}
    Path("unsigned.json").write_text(json.dumps(record, indent=2) + "\n")


def summary(verdict):
    """What a reviewer has to know before reading any variant: every check of a gate that did not pass, and what the gate cannot see."""
    checks = [{name: check[name] for name in ("metric", "value", "outcome", "reason", "action")} for check in verdict["checks"] if check["outcome"] != "pass"]
    return {"gate": verdict["gate"], "outcome": verdict["outcome"], "not_passed": checks, "limitations": verdict["limitations"]}


if __name__ == "__main__":
    main()
