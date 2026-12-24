"""Fetch one file: over the network, from a copy on disk, and with everything that can go wrong."""

import functools
import gzip
import hashlib
import json
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import pytest

FASTA = b">chr1\n" + b"ACGT" * 5000 + b"\n"
PACKED = gzip.compress(FASTA, mtime=0)
CHECKSUM = f"md5:{hashlib.md5(PACKED).hexdigest()}"
WORKFLOW = """
import json
import os
from pathlib import Path

from gwflow import Workflow
from gwflow_ont_reference_fetch import FetchParameters, SourceFile, reference_fetch

source = json.loads(Path(__file__).with_name("source.json").read_text())
gwf = Workflow(defaults={"cores": 1, "memory": "500m", "walltime": "00:10:00"})
gwf.task(reference_fetch(source=SourceFile(**source, listed_in="source.json"),
                         parameters=FetchParameters("genome.fa", decompress=True),
                         image=os.environ["WORKFLOW_SIF"]), alias="fetch")
"""


class Server(BaseHTTPRequestHandler):
    """Serve PACKED. A path with `cut` drops the first connection halfway, as a long download can."""

    def __init__(self, requests, *args):
        self.requests = requests
        super().__init__(*args)

    def do_GET(self):
        start = int(self.headers.get("Range", "bytes=0-").removeprefix("bytes=").rstrip("-"))
        self.requests.append((self.path, start))
        if self.path.startswith("/missing"):
            return self.send_error(404)
        self.send_response(206 if start else 200)
        self.send_header("Content-Length", str(len(PACKED) - start))
        self.end_headers()
        cut = len(PACKED) // 2 if "cut" in self.path and not start else None
        self.wfile.write(PACKED[start:cut])

    def log_message(self, *args):
        pass


@pytest.fixture
def server():
    requests = []
    with ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Server, requests)) as http:
        threading.Thread(target=http.serve_forever, daemon=True).start()
        http.url = f"http://127.0.0.1:{http.server_port}"
        http.requests = requests
        yield http
        http.shutdown()


@pytest.fixture
def fetch(run_directory, runtime_image, tmp_path):
    entry = tmp_path / "workflow.py"
    entry.write_text(WORKFLOW)

    def create(**source):
        return run_directory(entry, files={"source.json": {"checksum": CHECKSUM} | source},
                             env={"WORKFLOW_SIF": runtime_image("gwflow-ont-reference-fetch")})
    return create


def test_an_interrupted_download_continues_and_is_decompressed(fetch, server):
    run = fetch(url=f"{server.url}/cut.fa.gz")
    run.run()
    run.wait()
    assert (run.results / "fetch/genome.fa").read_bytes() == FASTA
    assert json.loads((run.results / "fetch/versions.json").read_text())["python"].startswith("3.12.")
    assert server.requests == [("/cut.fa.gz", 0), ("/cut.fa.gz", len(PACKED) // 2)]


def test_a_changed_file_is_refused(fetch, server):
    run = fetch(url=f"{server.url}/genome.fa.gz", checksum="sha256:" + "0" * 64)
    run.run()
    with pytest.raises(AssertionError) as failure:
        run.wait()
    assert hashlib.sha256(PACKED).hexdigest() in str(failure.value)
    assert not (run.results / "fetch").exists()


def test_a_copy_replaces_the_network_and_is_needed_only_once(fetch, server):
    run = fetch(url=f"{server.url}/missing.fa.gz")
    run.run()
    with pytest.raises(AssertionError, match=r"(?s)404.*without internet access"):
        run.wait()

    copy = run.write("copy.fa.gz", PACKED)
    run.write("source.json", {"checksum": CHECKSUM, "copy": "copy.fa.gz"})
    run.run()
    run.wait()
    assert (run.results / "fetch/genome.fa").read_bytes() == FASTA

    copy.unlink()
    assert run.plan() == {"fetch": "reuse"}
    run.write("source.json", {"checksum": CHECKSUM, "url": f"{server.url}/genome.fa.gz"})
    assert run.plan() == {"fetch": "reuse"}, "How the file arrives does not matter once it has been checked"
