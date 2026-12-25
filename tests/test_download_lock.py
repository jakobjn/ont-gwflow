"""The packages of a lock come from the shared cache, or from the network if they are not there yet. curl is real, and a local server stands in for the channel."""

import hashlib
import os
import ssl
import subprocess
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from threading import Thread

import pytest
from conftest import ROOT

HOST = "https://conda.anaconda.org/conda-forge"
CONTENT = {f"{subdir}/{name}-1.0-0.conda": name.encode() * 50_000 for subdir, name in [("noarch", "one"), ("noarch", "two"), ("linux-64", "three")]}


class Channel(ThreadingHTTPServer):
    """The packages of a small channel. `bad` holds the answers that a package gets before the good one."""
    daemon_threads = True

    def __init__(self, certificate):
        super().__init__(("127.0.0.1", 0), Answer)
        context = ssl.SSLContext(ssl.PROTOCOL_TLS_SERVER)
        context.load_cert_chain(certificate)
        self.socket = context.wrap_socket(self.socket, server_side=True)
        self.requests, self.bad = [], {}

    def handle_error(self, request, client_address):
        """A client that gives up is part of these tests."""


class Answer(BaseHTTPRequestHandler):
    def do_GET(self):
        name = self.path.removeprefix("/conda-forge/")
        self.server.requests.append(name)
        content = CONTENT[name]
        bad = self.server.bad.get(name)
        answer = bad.pop(0) if bad else "good"
        if answer == "busy":
            return self.send_error(503)
        self.send_response(200)
        self.send_header("Content-Length", len(content))
        self.end_headers()
        self.wfile.write({"good": content, "damaged": b"x" * len(content), "broken": content[:1000]}[answer])

    def log_message(self, *args):
        pass


@pytest.fixture(scope="module")
def certificate(tmp_path_factory):
    path = tmp_path_factory.mktemp("certificate") / "server.pem"
    subprocess.run(["openssl", "req", "-x509", "-newkey", "rsa:2048", "-nodes", "-days", "2", "-subj", "/CN=conda.anaconda.org",
                    "-keyout", path, "-out", path.with_suffix(".crt")], check=True, capture_output=True)
    with path.open("a") as stream:
        stream.write(path.with_suffix(".crt").read_text())
    return path


@pytest.fixture
def channel(certificate):
    server = Channel(certificate)
    Thread(target=server.serve_forever, daemon=True).start()
    yield server
    server.shutdown()
    server.server_close()


@pytest.fixture
def download(tmp_path, channel):
    """Start the script with an own cache, and with a curl that finds the local server at the address of the public one."""
    (tmp_path / ".curlrc").write_text(f'connect-to = "::127.0.0.1:{channel.server_port}"\ninsecure\n')
    lock = tmp_path / "small.lock"
    lock.write_text("# platform: linux-64\n@EXPLICIT\n" + "".join(
        f"{HOST}/{name}#{hashlib.sha256(content).hexdigest()}\n" for name, content in CONTENT.items()))

    def download(directory):
        return subprocess.Popen([ROOT / "scripts/download_lock.sh", lock, tmp_path / directory], cwd="/", text=True, stderr=subprocess.PIPE,
                                env={"PATH": os.environ["PATH"], "CURL_HOME": str(tmp_path), "XDG_CACHE_HOME": str(tmp_path / "cache")})
    return download


def finish(process):
    """The exit status of a download, and what it wrote."""
    error = process.communicate(timeout=120)[1]
    return process.returncode, error


def files(directory):
    return {path.relative_to(directory).as_posix(): path.read_bytes() for path in directory.rglob("*") if path.is_file()}


def cached(tmp_path):
    return files(tmp_path / "cache/ont-gwflow/packages")


IN_CACHE = {hashlib.sha256(content).hexdigest(): content for content in CONTENT.values()}


def test_a_package_is_downloaded_once(download, channel, tmp_path):
    assert finish(download("first")) == (0, "")
    assert files(tmp_path / "first") == CONTENT
    assert cached(tmp_path) == IN_CACHE
    assert sorted(channel.requests) == sorted(CONTENT)
    channel.shutdown()
    channel.server_close()
    assert finish(download("second")) == (0, "")
    assert files(tmp_path / "second") == CONTENT


def test_a_changed_copy_leaves_the_cache_as_it_was(download, tmp_path):
    finish(download("first"))
    with (tmp_path / "first/noarch/one-1.0-0.conda").open("ab") as stream:
        stream.write(b"x")
    assert cached(tmp_path) == IN_CACHE


def test_a_damaged_file_in_the_cache_is_fetched_again(download, channel, tmp_path):
    finish(download("first"))
    channel.requests.clear()
    damaged = tmp_path / "cache/ont-gwflow/packages" / hashlib.sha256(CONTENT["noarch/one-1.0-0.conda"]).hexdigest()
    damaged.write_bytes(b"x")
    assert finish(download("second")) == (0, "")
    assert channel.requests == ["noarch/one-1.0-0.conda"]
    assert files(tmp_path / "second") == CONTENT
    assert cached(tmp_path) == IN_CACHE


@pytest.mark.parametrize("answer", ["busy", "broken"])
def test_one_bad_transfer_does_not_stop_a_download(download, channel, tmp_path, answer):
    channel.bad["noarch/two-1.0-0.conda"] = [answer]
    status, error = finish(download("first"))
    assert status == 0, error
    assert files(tmp_path / "first") == CONTENT
    assert channel.requests.count("noarch/two-1.0-0.conda") == 2


def test_a_package_with_another_checksum_is_refused_by_name(download, channel, tmp_path):
    channel.bad["noarch/two-1.0-0.conda"] = ["damaged"] * 10
    status, error = finish(download("first"))
    assert status != 0
    assert "two-1.0-0.conda" in error and "one-1.0-0.conda" not in error
    good = {digest: content for digest, content in IN_CACHE.items() if content != CONTENT["noarch/two-1.0-0.conda"]}
    assert cached(tmp_path) == good, "The good packages stay, and the bad one does not get into the cache"


def test_downloads_at_the_same_time_do_not_disturb_each_other(download, tmp_path):
    names = [f"copy{number}" for number in range(6)]
    assert [finish(process) for process in [download(name) for name in names]] == [(0, "")] * len(names)
    assert all(files(tmp_path / name) == CONTENT for name in names)
    assert cached(tmp_path) == IN_CACHE
