"""Decide the one required CI check from the results of the other jobs. Uses only the standard library."""

import json
import os
import sys


def main():
    needs = json.loads(os.environ["NEEDS"])
    nothing_selected = needs["classify"]["outputs"].get("packages") == "[]"
    failed = False
    for job, need in needs.items():
        expected = "skipped" if job == "packages" and nothing_selected else "success"
        if need["result"] == expected:
            print(f"{job}: {expected}")
        else:
            print(f"{job}: {need['result']}, expected {expected}")
            failed = True
    return failed


if __name__ == "__main__":
    sys.exit(main())
