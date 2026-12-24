"""Get one file and check it against its published checksum. Runs in the job, and on a node with internet access."""

import gzip
import hashlib
import http.client
import json
import platform
import shutil
import sys
import time
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen


def download(url, path, pause=30):
    """Download to a path. Once data has arrived, continue after an interruption instead of starting again."""
    idle = 0
    while True:
        before = path.stat().st_size if path.exists() else 0
        try:
            if receive(url, path, before):
                return
            problem = "the connection closed early"
        except HTTPError as error:
            if error.code == 416:  # Nothing is left to send.
                return
            problem = error
        except (OSError, http.client.HTTPException) as error:
            problem = error
        after = path.stat().st_size if path.exists() else 0
        idle = idle + 1 if after <= before else 0
        if not after or idle == 10:
            raise OSError(f"Cannot download {url}: {problem}")
        if idle:
            time.sleep(pause)


def receive(url, path, start):
    """Append to a partial file, and return whether it is complete."""
    headers = {"User-Agent": "reference-fetch"} | ({"Range": f"bytes={start}-"} if start else {})
    with urlopen(Request(url, headers=headers), timeout=60) as response:
        continued = response.status == 206
        with path.open("ab" if continued else "wb") as output:
            shutil.copyfileobj(response, output, 1 << 20)
        length = response.headers["Content-Length"]
    return length is None or path.stat().st_size == int(length) + (start if continued else 0)


def check(path, checksum):
    """Raise unless the file has a checksum such as `md5:...` or `sha256:...`."""
    algorithm, expected = checksum.split(":")
    with path.open("rb") as stream:
        found = hashlib.file_digest(stream, algorithm).hexdigest()
    if found != expected:
        raise ValueError(f"{path.name} has the {algorithm} checksum {found}, not the published {expected}")


def main(output, decompress):
    source = json.loads(Path("source.json").read_text())
    if "copy" in source["files"]:
        path = Path(source["files"]["copy"])
    else:
        path = Path("download")
        try:
            download(source["metadata"]["url"], path)
        except OSError as error:
            sys.exit(f"{error}\nOn a cluster without internet access, download the file on another node first.")
    try:
        check(path, source["identity"]["checksum"])
    except ValueError as error:
        sys.exit(str(error))
    with (gzip.open if decompress else open)(path, "rb") as packed, open(output, "wb") as unpacked:
        shutil.copyfileobj(packed, unpacked, 1 << 20)
    Path("versions.json").write_text(json.dumps({"python": platform.python_version()}) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] == "decompress")
