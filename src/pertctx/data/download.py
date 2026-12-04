"""Download the external files listed in configs/data_sources.yaml.

Every file is checked against the size and MD5 checksum published by its
source. A file that does not match is deleted, never silently used.

Files are saved to <data_dir>/raw/<filename>. Files in raw/ are never edited;
processing steps write to <data_dir>/interim/ or <data_dir>/processed/.
"""

from __future__ import annotations

import hashlib
import re
import shutil
import time
from dataclasses import dataclass, fields
from pathlib import Path

import requests
import yaml
from tqdm import tqdm

from pertctx.config import REPO_ROOT

SOURCES_FILE = REPO_ROOT / "configs" / "data_sources.yaml"
USER_AGENT = "pertctx-downloader"  # some servers reject Python's default user agent
CHUNK_BYTES = 8 * 1024 * 1024
_MD5_RE = re.compile(r"^[0-9a-f]{32}$")


class ChecksumError(RuntimeError):
    """A file's size or MD5 does not match the published value."""


class IncompleteDownload(requests.ConnectionError):
    """The connection ended before the whole file arrived.

    A subclass of ConnectionError so the retry loop treats a short read the
    same as a dropped connection: wait, then resume from what is on disk.
    """


@dataclass(frozen=True)
class DataSource:
    name: str
    url: str
    filename: str
    size_bytes: int
    md5: str
    source: str
    citation: str

    def path(self, data_dir: Path) -> Path:
        return Path(data_dir) / "raw" / self.filename


def load_sources(path: Path = SOURCES_FILE) -> dict[str, DataSource]:
    """Read and validate the data manifest."""
    with open(path) as fh:
        data = yaml.safe_load(fh) or {}
    required = {f.name for f in fields(DataSource)} - {"name"}

    sources = {}
    for name, entry in data.items():
        if not isinstance(entry, dict):
            raise ValueError(f"{path}: entry '{name}' must be a mapping")
        missing, unknown = required - set(entry), set(entry) - required
        if missing or unknown:
            raise ValueError(
                f"{path}: entry '{name}' has missing {sorted(missing)} / unknown {sorted(unknown)}"
            )
        src = DataSource(name=name, **entry)
        fname = Path(src.filename)
        if fname.is_absolute() or ".." in fname.parts:
            raise ValueError(f"{path}: '{name}' filename must be a relative path inside raw/")
        if not isinstance(src.md5, str) or not _MD5_RE.match(src.md5):
            raise ValueError(
                f"{path}: '{name}' md5 must be a quoted string of 32 lowercase hex characters"
            )
        if not isinstance(src.size_bytes, int) or src.size_bytes <= 0:
            raise ValueError(f"{path}: '{name}' size_bytes must be a positive integer")
        sources[name] = src
    return sources


def md5sum(path: Path) -> str:
    h = hashlib.md5(usedforsecurity=False)
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(CHUNK_BYTES), b""):
            h.update(chunk)
    return h.hexdigest()


def _check(src: DataSource, size: int, digest: str, label: str) -> None:
    if size != src.size_bytes:
        raise ChecksumError(f"{label}: size {size:,} bytes, expected {src.size_bytes:,}")
    if digest != src.md5:
        raise ChecksumError(f"{label}: MD5 {digest}, expected {src.md5}")


def verify(src: DataSource, data_dir: Path) -> Path:
    """Check an already-downloaded file. Raises FileNotFoundError or ChecksumError."""
    path = src.path(data_dir)
    if not path.exists():
        raise FileNotFoundError(f"{src.name}: not downloaded ({path})")
    _check(src, path.stat().st_size, md5sum(path), str(path))
    return path


def download(
    src: DataSource,
    data_dir: Path,
    *,
    force: bool = False,
    session: requests.Session | None = None,
    progress: bool = True,
    retries: int = 10,
    retry_wait: float = 15.0,
    max_wait: float = 60.0,
) -> Path:
    """Download one file and verify it. Skips the download if a verified copy exists.

    Connection failures, timeouts and short reads are retried, waiting
    retry_wait, 2x, 3x ... up to max_wait. Each retry resumes from the bytes
    already on disk, so a large file survives a server that drops the
    connection repeatedly -- Zenodo does this, and without resume a 1 GB file
    may never arrive. Checksum mismatches and HTTP errors such as 404 are not
    retried.
    """
    dest = src.path(data_dir)
    if dest.exists() and not force:
        try:
            return verify(src, data_dir)
        except ChecksumError as err:
            raise ChecksumError(f"{err}. Existing file is bad; re-run with --force.") from err

    dest.parent.mkdir(parents=True, exist_ok=True)
    free = shutil.disk_usage(dest.parent).free
    if free < src.size_bytes * 1.05:
        raise OSError(
            f"{src.name}: needs {src.size_bytes / 1e9:.2f} GB, only {free / 1e9:.2f} GB free "
            f"in {dest.parent}"
        )

    http = session or requests.Session()
    for attempt in range(1, retries + 1):
        try:
            return _fetch(src, dest, http, progress)
        except (
            requests.ConnectionError,
            requests.Timeout,
            requests.exceptions.ChunkedEncodingError,  # connection dropped mid-download
        ) as err:
            if attempt == retries:
                raise
            wait = min(retry_wait * attempt, max_wait)
            print(
                f"{src.name}: {type(err).__name__} on attempt {attempt}/{retries}, "
                f"resuming in {wait:.0f}s"
            )
            time.sleep(wait)
    raise AssertionError("unreachable")


def _fetch(src: DataSource, dest: Path, http: requests.Session, progress: bool) -> Path:
    """One download attempt, resuming a partial .part file if one is present.

    The .part file survives a dropped connection on purpose, so the next
    attempt asks for the remaining bytes with a Range header instead of
    starting again. Some servers honour ranges without advertising it on a
    HEAD request, so the range is requested and the reply's status decides:
    206 means resume, 200 means the server sent the whole file and the partial
    bytes are discarded.

    The MD5 is computed by reading the finished file rather than incrementally,
    because bytes written by an earlier attempt were never hashed.
    """
    part = dest.with_name(dest.name + ".part")  # renamed to dest only after verification
    have = part.stat().st_size if part.exists() else 0
    if have >= src.size_bytes:
        have = 0  # overshot or stale; the published size is the authority
        part.unlink(missing_ok=True)

    headers = {"User-Agent": USER_AGENT}
    if have:
        headers["Range"] = f"bytes={have}-"

    try:
        with http.get(src.url, stream=True, timeout=60, headers=headers) as r:
            r.raise_for_status()
            resuming = r.status_code == 206
            if not resuming:
                have = 0
            # The server's own Content-Length separates "the connection died"
            # from "the file upstream is not the size the manifest claims".
            # Only the first is worth retrying; the second would otherwise be
            # retried with backoff until the attempts ran out.
            promised = r.headers.get("Content-Length")
            if promised is not None and have + int(promised) != src.size_bytes:
                part.unlink(missing_ok=True)
                raise ChecksumError(
                    f"{src.name}: source size {have + int(promised):,} bytes, "
                    f"expected {src.size_bytes:,}. Re-run "
                    f"scripts/make_data_sources.py if the source was updated."
                )
            with (
                open(part, "ab" if resuming else "wb") as fh,
                tqdm(
                    total=src.size_bytes,
                    initial=have,
                    unit="B",
                    unit_scale=True,
                    desc=src.name,
                    disable=not progress,
                ) as bar,
            ):
                for chunk in r.iter_content(CHUNK_BYTES):
                    fh.write(chunk)
                    bar.update(len(chunk))
    except requests.HTTPError:
        part.unlink(missing_ok=True)  # 404 and friends will not improve on retry
        raise

    size = part.stat().st_size
    if size < src.size_bytes:
        raise IncompleteDownload(f"{src.name}: {size:,} of {src.size_bytes:,} bytes; will resume")
    try:
        _check(src, size, md5sum(part), f"{src.name} (download)")
    except ChecksumError:
        part.unlink(missing_ok=True)  # corrupt; resuming would preserve the damage
        raise
    part.replace(dest)
    return dest
