"""Random access to a remote file over HTTP range requests.

Lets h5py open a multi-gigabyte remote h5ad and read only the metadata blocks
it needs, instead of downloading the whole file. h5py accepts any object with
read/seek/tell, so a ranged reader with a block cache is enough: auditing a
65 GB dataset's obs columns costs a few megabytes.

    from pertctx.remote import RangeReader
    import h5py

    with RangeReader(url) as f, h5py.File(f, "r") as h:
        print(list(h["obs"].keys()))

Note that some hosts sign their download URLs with a short expiry -- figshare's
last about ten seconds -- so the URL is re-resolved whenever a read is refused.
"""

from urllib.parse import urljoin

import requests

BLOCK = 1 << 20  # 1 MiB; HDF5 metadata is scattered, so cache whole blocks
USER_AGENT = "pertctx-metadata-probe/0.0.1"


class RangeReader:
    """A seekable, read-only file-like view of an HTTP resource."""

    def __init__(self, url, session=None, block=BLOCK):
        self.src = url
        self.block = block
        self.s = session or requests.Session()
        self.s.headers["User-Agent"] = USER_AGENT
        self._resolve()
        self.size = self._length()
        self.pos = 0
        self.cache = {}
        self.n_req = 0
        self.n_bytes = 0

    # -- plumbing ------------------------------------------------------

    def _resolve(self):
        """Follow one redirect hop, keeping the signed URL it points to.

        A Location header may be relative, which is legal, so it is resolved
        against the URL that was requested rather than used verbatim.
        """
        r = self.s.get(self.src, allow_redirects=False, timeout=60)
        location = r.headers.get("Location")
        self.url = urljoin(self.src, location) if location else self.src

    def _length(self):
        head = self.s.head(self.url, timeout=60)
        n = int(head.headers.get("Content-Length") or 0)
        if n:
            return n
        # Some hosts refuse HEAD; a one-byte range still reports the total.
        r = self.s.get(self.url, headers={"Range": "bytes=0-0"}, timeout=60)
        r.raise_for_status()
        return int(r.headers["Content-Range"].split("/")[-1])

    def _fetch(self, i):
        lo = i * self.block
        hi = min(lo + self.block, self.size) - 1
        hdr = {"Range": f"bytes={lo}-{hi}"}
        r = self.s.get(self.url, headers=hdr, timeout=120)
        if r.status_code in (400, 403, 404):  # signed URL most likely expired
            self._resolve()
            r = self.s.get(self.url, headers=hdr, timeout=120)
        r.raise_for_status()
        self.n_req += 1
        self.n_bytes += len(r.content)
        return r.content

    def _block_at(self, i):
        if i not in self.cache:
            self.cache[i] = self._fetch(i)
        return self.cache[i]

    # -- file-like interface -------------------------------------------

    def read(self, n=-1):
        if n is None or n < 0:
            n = self.size - self.pos
        out = bytearray()
        while n > 0 and self.pos < self.size:
            i, off = divmod(self.pos, self.block)
            chunk = self._block_at(i)[off : off + n]
            if not chunk:
                break
            out += chunk
            self.pos += len(chunk)
            n -= len(chunk)
        return bytes(out)

    def seek(self, offset, whence=0):
        base = {0: 0, 1: self.pos, 2: self.size}[whence]
        self.pos = max(0, base + offset)
        return self.pos

    def tell(self):
        return self.pos

    def readable(self):
        return True

    def seekable(self):
        return True

    def writable(self):
        return False

    def close(self):
        self.s.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False
