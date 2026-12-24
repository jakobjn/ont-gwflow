"""Solve the environment.yml in a directory and write the explicit lock beside it."""

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path


def write_lock(directory):
    directory = Path(directory).resolve()
    conda = os.environ.get("CONDA_EXE", "conda")
    with tempfile.TemporaryDirectory() as temporary:
        prefix = Path(temporary, "env")
        subprocess.run([conda, "env", "create", "--quiet", "--prefix", prefix,
                        "--file", directory / "environment.yml"], check=True, stdout=2)
        # `conda list --explicit` prints the caller's channel token, and older versions lack --sha256.
        records = [json.loads(path.read_text()) for path in (prefix / "conda-meta").glob("*.json")]
    lines = ["# platform: linux-64", "@EXPLICIT"]
    for record in sorted(records, key=lambda record: record["name"]):
        url = re.sub(r"/t/[^/]+/", "/", record["url"])
        lines.append(f"{url}#{record['sha256']}")
    lock = directory / "conda-linux-64.lock"
    lock.write_text("\n".join(lines) + "\n")
    return lock
