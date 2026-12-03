"""RangeReader tests against a local HTTP server (no internet needed).

Python's SimpleHTTPRequestHandler does not serve Range requests, so these use
a small handler that does, plus endpoints that mimic a redirect to a signed
URL and the short expiry such URLs usually carry.
"""

import http.server
import threading

import h5py
import numpy as np
import pytest

from pertctx.remote import RangeReader

PAYLOAD = bytes(range(256)) * 4096  # 1 MiB, so block boundaries get exercised


class RangeHandler(http.server.BaseHTTPRequestHandler):
    """Serves PAYLOAD at /file.bin with Range support.

    /redirect   302s to /file.bin
    /signed     302s to /file.bin?token=<current>, and a stale token is
                refused with 403, as an expired signed URL would be.
    """

    body = PAYLOAD

    def log_message(self, *args):
        pass

    # -- helpers

    def _token_ok(self):
        if "token=" not in self.path:
            return True
        got = self.path.split("token=")[1].split("&")[0]
        return got == str(self.server.token)

    def _send_redirect(self, target):
        self.send_response(302)
        self.send_header("Location", target)
        self.send_header("Content-Length", "0")
        self.end_headers()

    def _range(self):
        rng = self.headers.get("Range")
        if not rng:
            return None
        lo, _, hi = rng.removeprefix("bytes=").partition("-")
        lo = int(lo)
        hi = int(hi) if hi else len(self.body) - 1
        return lo, min(hi, len(self.body) - 1)

    # -- verbs

    def do_HEAD(self):  # noqa: N802 - BaseHTTPRequestHandler naming
        if not self._token_ok():
            self.send_error(403)
            return
        self.send_response(200)
        self.send_header("Content-Length", str(len(self.body)))
        self.send_header("Accept-Ranges", "bytes")
        self.end_headers()

    def do_GET(self):  # noqa: N802
        if self.path.startswith("/redirect"):
            self._send_redirect("/file.bin")
            return
        if self.path.startswith("/signed"):
            self._send_redirect(f"/file.bin?token={self.server.token}")
            return
        if not self._token_ok():
            self.server.refusals += 1
            self.send_error(403)
            return

        span = self._range()
        if span is None:
            self.send_response(200)
            self.send_header("Content-Length", str(len(self.body)))
            self.end_headers()
            self.wfile.write(self.body)
            return

        lo, hi = span
        chunk = self.body[lo : hi + 1]
        self.send_response(206)
        self.send_header("Content-Range", f"bytes {lo}-{hi}/{len(self.body)}")
        self.send_header("Content-Length", str(len(chunk)))
        self.end_headers()
        self.wfile.write(chunk)


@pytest.fixture
def server():
    httpd = http.server.ThreadingHTTPServer(("127.0.0.1", 0), RangeHandler)
    httpd.token = 1
    httpd.refusals = 0
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    yield httpd, f"http://127.0.0.1:{httpd.server_address[1]}"
    httpd.shutdown()


def test_reports_remote_size(server):
    _, base = server
    with RangeReader(f"{base}/file.bin") as f:
        assert f.size == len(PAYLOAD)


def test_reads_whole_body(server):
    _, base = server
    with RangeReader(f"{base}/file.bin") as f:
        assert f.read() == PAYLOAD


def test_seek_and_partial_read(server):
    _, base = server
    with RangeReader(f"{base}/file.bin") as f:
        f.seek(1000)
        assert f.tell() == 1000
        assert f.read(16) == PAYLOAD[1000:1016]
        f.seek(-8, 2)
        assert f.read() == PAYLOAD[-8:]


def test_small_read_fetches_one_block_only(server):
    _, base = server
    with RangeReader(f"{base}/file.bin", block=64 * 1024) as f:
        f.seek(5)
        f.read(10)
        assert f.n_req == 1
        assert f.n_bytes == 64 * 1024


def test_repeat_read_is_cached(server):
    _, base = server
    with RangeReader(f"{base}/file.bin") as f:
        f.seek(0)
        f.read(32)
        before = f.n_req
        f.seek(0)
        f.read(32)
        assert f.n_req == before


def test_follows_redirect_to_signed_url(server):
    _, base = server
    with RangeReader(f"{base}/redirect") as f:
        assert f.read(8) == PAYLOAD[:8]


def test_reresolves_when_signed_url_expires(server):
    httpd, base = server
    with RangeReader(f"{base}/signed") as f:
        httpd.token += 1  # the URL resolved at construction is now stale
        assert f.read(8) == PAYLOAD[:8]
        assert httpd.refusals == 1  # refused once, then re-resolved


def test_h5py_can_read_metadata_through_reader(server, tmp_path, monkeypatch):
    """End to end: h5py opens a real HDF5 file over range requests."""
    path = tmp_path / "small.h5"
    with h5py.File(path, "w") as h:
        grp = h.create_group("obs")
        grp.create_dataset("gem_group", data=np.arange(500, dtype="int64"))
        grp.attrs["column-order"] = np.array([b"gem_group"])

    monkeypatch.setattr(RangeHandler, "body", path.read_bytes())
    with RangeReader(f"{base_of(server)}/file.bin") as f, h5py.File(f, "r") as h:
        assert list(h["obs"].keys()) == ["gem_group"]
        assert h["obs"]["gem_group"].shape == (500,)


def base_of(server):
    return server[1]
