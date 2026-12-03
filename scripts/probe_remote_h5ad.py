"""Read only the obs metadata out of a remote h5ad, via HTTP range requests.

Avoids downloading a multi-gigabyte file to answer a question about its
columns. h5py accepts any object with read/seek/tell, so a small ranged
reader with a block cache is enough.
"""

import sys

import h5py
import requests

BLOCK = 1 << 20  # 1 MiB blocks


class RangeReader:
    def __init__(self, url, session=None):
        self.s = session or requests.Session()
        self.s.headers["User-Agent"] = "pertctx-metadata-probe/0.0.1"
        self.src = url
        # figshare's signed URL expires in ~10 s, so it is re-resolved on 403
        self._resolve()
        h = self.s.head(self.url)
        self.size = int(h.headers.get("Content-Length") or 0)
        if not self.size:
            r = self.s.get(self.url, headers={"Range": "bytes=0-0"})
            self.size = int(r.headers["Content-Range"].split("/")[-1])
        self.pos = 0
        self.cache = {}
        self.n_req = 0
        self.n_bytes = 0

    def _resolve(self):
        r = self.s.get(self.src, allow_redirects=False)
        self.url = r.headers.get("Location", self.src)

    def _block(self, i):
        if i not in self.cache:
            lo = i * BLOCK
            hi = min(lo + BLOCK, self.size) - 1
            hdr = {"Range": f"bytes={lo}-{hi}"}
            r = self.s.get(self.url, headers=hdr)
            if r.status_code in (400, 403):  # signed URL expired
                self._resolve()
                r = self.s.get(self.url, headers=hdr)
            r.raise_for_status()
            self.cache[i] = r.content
            self.n_req += 1
            self.n_bytes += len(r.content)
        return self.cache[i]

    def read(self, n=-1):
        if n < 0:
            n = self.size - self.pos
        out = bytearray()
        while n > 0 and self.pos < self.size:
            i = self.pos // BLOCK
            off = self.pos % BLOCK
            chunk = self._block(i)[off : off + n]
            if not chunk:
                break
            out += chunk
            self.pos += len(chunk)
            n -= len(chunk)
        return bytes(out)

    def seek(self, off, whence=0):
        base = {0: 0, 1: self.pos, 2: self.size}[whence]
        self.pos = base + off
        return self.pos

    def tell(self):
        return self.pos

    def readable(self):
        return True

    def seekable(self):
        return True

    def close(self):
        self.s.close()


def describe(url):
    f = RangeReader(url)
    print(f"remote size: {f.size / 1e9:.2f} GB")
    h = h5py.File(f, "r")
    print(f"top-level keys: {list(h.keys())}")
    print()

    obs = h["obs"]
    order = obs.attrs.get("column-order")
    cols = list(order) if order is not None else list(obs.keys())
    cols = [c.decode() if isinstance(c, bytes) else str(c) for c in cols]
    idx = obs.attrs.get("_index", "_index")
    idx = idx.decode() if isinstance(idx, bytes) else str(idx)

    print(f"obs index key : {idx}")
    print(f"obs columns ({len(cols)}):")
    for c in cols:
        node = obs[c]
        if isinstance(node, h5py.Group):
            cats = node["categories"]
            n = cats.shape[0]
            sample = cats[: min(n, 8)]
            sample = [s.decode() if isinstance(s, bytes) else s for s in sample]
            print(f"  {c!r:34s} categorical  n_categories={n}")
            print(f"      first: {sample}")
        else:
            print(f"  {c!r:34s} dtype={node.dtype}  shape={node.shape}")
    print()
    print(f"n_obs (from index): {obs[idx].shape[0]:,}")
    print(f"requests issued: {f.n_req}   bytes pulled: {f.n_bytes / 1e6:.1f} MB")
    h.close()
    f.close()


if __name__ == "__main__":
    describe(sys.argv[1])
