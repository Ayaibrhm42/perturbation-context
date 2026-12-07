"""Download X-Atlas/Orion HCT116 (109 parquet files, 46.6 GB) and keep it.

The first pass (scripts/pseudobulk_orion.py) deleted each file after summing
it, which left no way to filter cells afterwards. This keeps the raw files
under <data_dir>/raw/orion2025_hct116/, so cell-level quality control can be
applied, changed and rerun without downloading again.

Each file is checked against the SHA-256 Hugging Face records for it (check
1.1); a verified file is recorded in verified.json and skipped on a rerun.
Interrupted downloads resume.

Usage:
    python scripts/download_orion.py
"""

import json
import sys
from pathlib import Path

import requests

sys.path.insert(0, str(Path(__file__).parent))
from pseudobulk_orion import API, FILE_URL, HEADERS, fetch  # noqa: E402

from pertctx.config import load_config  # noqa: E402


def main():
    out = load_config().paths.data_dir / "raw" / "orion2025_hct116"
    out.mkdir(parents=True, exist_ok=True)
    tree = requests.get(API, headers=HEADERS, timeout=120).json()
    files = [
        f
        for f in tree
        if f["type"] == "file"
        and (f["path"].startswith("data/HCT116_") or f["path"].startswith("metadata/"))
    ]
    files.sort(key=lambda f: f["path"])
    record = out / "verified.json"
    done = json.loads(record.read_text()) if record.exists() else {}
    total = sum(f["lfs"]["size"] if "lfs" in f else f["size"] for f in files)
    print(f"{len(files)} files, {total / 1e9:.1f} GB", flush=True)
    for i, f in enumerate(files, 1):
        dest = out / f["path"]
        dest.parent.mkdir(parents=True, exist_ok=True)
        sha = f["lfs"]["oid"] if "lfs" in f else None
        if done.get(f["path"]) == sha and dest.exists():
            continue
        if sha is None:  # small non-LFS file: no SHA-256 published
            dest.write_bytes(
                requests.get(FILE_URL.format(path=f["path"]), headers=HEADERS, timeout=120).content
            )
        elif not fetch(FILE_URL.format(path=f["path"]), dest, sha):
            dest.unlink(missing_ok=True)
            raise SystemExit(f"{f['path']}: SHA-256 mismatch (check 1.1), stopping")
        done[f["path"]] = sha
        record.write_text(json.dumps(done, indent=1))
        print(f"{f['path']} ok ({i}/{len(files)})", flush=True)
    print("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
