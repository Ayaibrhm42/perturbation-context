"""Downloader tests against a local HTTP server (no internet needed)."""

import functools
import hashlib
import http.server
import threading
from pathlib import Path

import pytest
import requests

from pertctx.data.download import (
    SOURCES_FILE,
    ChecksumError,
    DataSource,
    download,
    load_sources,
    verify,
)

PAYLOAD = b"ACGT" * 50_000  # 200 kB of fake data
PAYLOAD_MD5 = hashlib.md5(PAYLOAD).hexdigest()


@pytest.fixture
def server(tmp_path):
    """Serve tmp_path/www over HTTP on a free local port."""
    www = tmp_path / "www"
    www.mkdir()
    (www / "file.bin").write_bytes(PAYLOAD)

    class QuietHandler(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *args):
            pass

    handler = functools.partial(QuietHandler, directory=str(www))
    httpd = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    yield f"http://127.0.0.1:{httpd.server_address[1]}"
    httpd.shutdown()


def make_source(url: str, md5: str = PAYLOAD_MD5, size: int = len(PAYLOAD)) -> DataSource:
    return DataSource(
        name="test_file",
        url=url,
        filename="test/file.bin",
        size_bytes=size,
        md5=md5,
        source="test",
        citation="test",
    )


def test_download_saves_verified_file_in_raw(server, tmp_path):
    data_dir = tmp_path / "data"
    path = download(make_source(f"{server}/file.bin"), data_dir, progress=False)
    assert path == data_dir / "raw" / "test" / "file.bin"
    assert path.read_bytes() == PAYLOAD
    assert not path.with_name("file.bin.part").exists()


def test_wrong_md5_is_rejected_and_nothing_kept(server, tmp_path):
    data_dir = tmp_path / "data"
    src = make_source(f"{server}/file.bin", md5="0" * 32)
    with pytest.raises(ChecksumError, match="MD5"):
        download(src, data_dir, progress=False)
    assert list((data_dir / "raw" / "test").iterdir()) == []  # no file, no .part


def test_wrong_size_is_rejected(server, tmp_path):
    src = make_source(f"{server}/file.bin", size=len(PAYLOAD) + 1)
    with pytest.raises(ChecksumError, match="size"):
        download(src, tmp_path / "data", progress=False)


def test_existing_good_file_is_not_downloaded_again(server, tmp_path):
    data_dir = tmp_path / "data"
    src = make_source(f"{server}/file.bin")
    download(src, data_dir, progress=False)
    offline = make_source("http://127.0.0.1:9/unreachable")  # would fail if it tried
    assert download(offline, data_dir, progress=False).read_bytes() == PAYLOAD


def test_corrupted_existing_file_is_detected(server, tmp_path):
    data_dir = tmp_path / "data"
    src = make_source(f"{server}/file.bin")
    path = download(src, data_dir, progress=False)
    path.write_bytes(b"X" + PAYLOAD[1:])  # flip one byte, same size
    with pytest.raises(ChecksumError, match="--force"):
        download(src, data_dir, progress=False)
    with pytest.raises(ChecksumError):
        verify(src, data_dir)
    assert download(src, data_dir, force=True, progress=False).read_bytes() == PAYLOAD


def test_http_error_leaves_no_partial_file(server, tmp_path):
    data_dir = tmp_path / "data"
    with pytest.raises(Exception, match="404"):
        download(make_source(f"{server}/missing.bin"), data_dir, progress=False)
    assert not any((data_dir / "raw").rglob("*.part"))


class FlakySession(requests.Session):
    """Refuses the first `failures` connections, then behaves normally."""

    def __init__(self, failures: int):
        super().__init__()
        self.failures = failures
        self.calls = 0

    def get(self, *args, **kwargs):
        self.calls += 1
        if self.calls <= self.failures:
            raise requests.ConnectionError("simulated: connection refused")
        return super().get(*args, **kwargs)


def test_connection_failures_are_retried(server, tmp_path):
    session = FlakySession(failures=2)
    src = make_source(f"{server}/file.bin")
    path = download(src, tmp_path / "data", session=session, retry_wait=0, progress=False)
    assert path.read_bytes() == PAYLOAD
    assert session.calls == 3


def test_gives_up_after_max_retries(server, tmp_path):
    session = FlakySession(failures=10)
    src = make_source(f"{server}/file.bin")
    with pytest.raises(requests.ConnectionError):
        download(src, tmp_path / "data", session=session, retries=3, retry_wait=0, progress=False)
    assert session.calls == 3


def test_project_manifest_is_valid():
    sources = load_sources(SOURCES_FILE)
    assert sources, "data_sources.yaml is empty"
    for src in sources.values():
        assert src.url.startswith("https://")


@pytest.mark.parametrize(
    "entry, message",
    [
        ("filename: ../../etc/x", "relative path"),
        ("md5: NOTAHASH", "md5"),
        ("md5: " + "1" * 32, "quoted string"),  # unquoted digits: YAML reads a number
        ("size_bytes: 0", "size_bytes"),
    ],
)
def test_bad_manifest_entries_are_rejected(tmp_path, entry, message):
    good = {
        "url": "https://example.org/f",
        "filename": "f",
        "size_bytes": "1",
        "md5": '"' + "0" * 32 + '"',
        "source": "s",
        "citation": "c",
    }
    key = entry.split(":")[0]
    good[key] = entry.split(": ", 1)[1]
    text = "x:\n" + "".join(f"  {k}: {v}\n" for k, v in good.items())
    manifest = tmp_path / "sources.yaml"
    manifest.write_text(text)
    with pytest.raises(ValueError, match=message):
        load_sources(manifest)


def test_manifest_missing_field_is_rejected(tmp_path):
    manifest = tmp_path / "sources.yaml"
    manifest.write_text("x:\n  url: https://example.org/f\n")
    with pytest.raises(ValueError, match="missing"):
        load_sources(manifest)


def test_raw_path_layout():
    src = make_source("https://example.org/f")
    assert src.path(Path("/d")) == Path("/d/raw/test/file.bin")
