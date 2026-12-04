"""Downloader tests against a local HTTP server (no internet needed)."""

import functools
import hashlib
import http.server
import threading
from pathlib import Path

import pytest
import requests

import pertctx.data.download as dl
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


class DroppingRangeHandler(http.server.BaseHTTPRequestHandler):
    """Serves PAYLOAD with Range support, optionally cutting the body short.

    `cut_after` makes the handler declare the full length but send fewer bytes
    and close, which is what a flaky CDN does and what the resume path has to
    survive. `ranges` records the Range header of every request so a test can
    assert the second attempt asked only for the remainder.
    """

    cut_after = None  # bytes to send before dropping; None sends everything
    honour_range = True
    ranges: list = []

    def log_message(self, *args):
        pass

    def do_GET(self):
        rng = self.headers.get("Range")
        type(self).ranges.append(rng)
        start = 0
        if rng and self.honour_range:
            start = int(rng.split("=")[1].split("-")[0])
        body = PAYLOAD[start:]
        self.send_response(206 if start else 200)
        self.send_header("Content-Length", str(len(body)))
        if start:
            self.send_header("Content-Range", f"bytes {start}-{len(PAYLOAD) - 1}/{len(PAYLOAD)}")
        self.end_headers()
        cut = self.cut_after
        self.wfile.write(body if cut is None else body[:cut])
        if cut is not None:
            self.close_connection = True


@pytest.fixture
def dropping_server():
    """A server that honours Range and can truncate its reply."""
    DroppingRangeHandler.cut_after = None
    DroppingRangeHandler.honour_range = True
    DroppingRangeHandler.ranges = []
    httpd = http.server.ThreadingHTTPServer(("127.0.0.1", 0), DroppingRangeHandler)
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    yield f"http://127.0.0.1:{httpd.server_address[1]}", DroppingRangeHandler
    httpd.shutdown()


@pytest.fixture
def small_chunks(monkeypatch):
    """Chunks smaller than the payload, so a dropped reply leaves bytes behind."""
    monkeypatch.setattr(dl, "CHUNK_BYTES", 4096)


def test_resume_asks_only_for_the_missing_bytes(dropping_server, tmp_path, small_chunks):
    url, handler = dropping_server
    handler.cut_after = 40_000  # drop a fifth of the way in
    src = make_source(f"{url}/file.bin")

    # First attempt drops; the retry resumes and completes.
    def stop_cutting(*_):
        handler.cut_after = None

    original = dl._fetch

    def fetch_then_heal(*args, **kwargs):
        try:
            return original(*args, **kwargs)
        finally:
            stop_cutting()

    import unittest.mock

    with unittest.mock.patch.object(dl, "_fetch", fetch_then_heal):
        path = download(src, tmp_path / "data", retry_wait=0, progress=False)

    # The file being byte-identical is itself the proof the offset was right:
    # a wrong resume point would duplicate or skip bytes. The offset is not
    # exactly where the server cut, because only whole chunks reach disk.
    assert path.read_bytes() == PAYLOAD
    assert handler.ranges[0] is None
    offset = int(handler.ranges[1].removeprefix("bytes=").rstrip("-"))
    assert 0 < offset <= 40_000


def test_partial_file_survives_a_dropped_connection(dropping_server, tmp_path, small_chunks):
    url, handler = dropping_server
    handler.cut_after = 40_000
    src = make_source(f"{url}/file.bin")
    # A dropped body arrives as ChunkedEncodingError, which is a
    # RequestException but not a ConnectionError.
    with pytest.raises(requests.RequestException):
        download(src, tmp_path / "data", retries=2, retry_wait=0, progress=False)
    part = src.path(tmp_path / "data").with_suffix(".bin.part")
    assert part.exists() and part.stat().st_size > 0


def test_server_that_ignores_range_still_produces_a_correct_file(
    dropping_server, tmp_path, small_chunks
):
    """A 200 reply to a Range request means the partial bytes must be dropped,
    not appended to, or the file would be longer than the published size."""
    url, handler = dropping_server
    data_dir = tmp_path / "data"
    part = make_source(f"{url}/file.bin").path(data_dir).with_suffix(".bin.part")
    part.parent.mkdir(parents=True, exist_ok=True)
    part.write_bytes(PAYLOAD[:40_000])

    handler.honour_range = False
    path = download(make_source(f"{url}/file.bin"), data_dir, retry_wait=0, progress=False)
    assert path.read_bytes() == PAYLOAD


def test_corrupt_partial_is_discarded_rather_than_resumed(dropping_server, tmp_path, small_chunks):
    url, handler = dropping_server
    data_dir = tmp_path / "data"
    src = make_source(f"{url}/file.bin")
    part = src.path(data_dir).with_suffix(".bin.part")
    part.parent.mkdir(parents=True, exist_ok=True)
    part.write_bytes(b"\x00" * 40_000)  # right length, wrong bytes

    with pytest.raises(ChecksumError):
        download(src, data_dir, retry_wait=0, progress=False)
    assert not part.exists()


def test_oversized_partial_is_restarted(dropping_server, tmp_path):
    url, _ = dropping_server
    data_dir = tmp_path / "data"
    src = make_source(f"{url}/file.bin")
    part = src.path(data_dir).with_suffix(".bin.part")
    part.parent.mkdir(parents=True, exist_ok=True)
    part.write_bytes(PAYLOAD + b"extra junk")

    path = download(src, data_dir, retry_wait=0, progress=False)
    assert path.read_bytes() == PAYLOAD
