"""Stream X-Atlas/Orion HCT116 from Hugging Face and pseudobulk it, file by file.

The raw data are 109 parquet files, 46.6 GB, too large to keep. Each file is
downloaded, checked against the SHA-256 that Hugging Face records for it
(check 1.1 in docs/data-quality.md), read, added to running sums, and
deleted. Progress is saved after every file, so the run resumes where it
stopped.

What is kept, under <data_dir>/interim/orion2025_hct116/:

  * cells.parquet: per-cell metadata for every cell (for checks 1.3 and 1.6)
  * sums.npz: per profile, the summed raw counts and the number of cells.
    Perturbed cells are grouped by guide pair, as Replogle's pseudobulk is,
    but only for targets screened in the four existing lines. Control cells
    are summed per non-targeting guide pair and, separately, per batch. How
    controls become profiles is decided in the audit (check 1.7), from the
    cell counts, so nothing is fixed here that the check has to judge.
  * checks.json: per file, the SHA-256 result and any non-integer or
    negative count found (check 1.2).

Usage:
    python scripts/pseudobulk_orion.py            # resumes if interrupted
    python scripts/pseudobulk_orion.py --limit 1  # stop after one file
"""

import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import polars as pl
import requests
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).parent))
from run_four_lines import screens  # noqa: E402

from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import load_pseudobulk  # noqa: E402

REPO = "Xaira-Therapeutics/X-Atlas-Orion"
API = f"https://huggingface.co/api/datasets/{REPO}/tree/main?recursive=true"
FILE_URL = f"https://huggingface.co/datasets/{REPO}/resolve/main/{{path}}"
CONTROL = "Non-Targeting"
META = [
    "cell_barcode",
    "sample",
    "num_features",
    "guide_target",
    "gene_target",
    "n_genes_by_counts",
    "total_counts",
    "total_counts_mt",
    "pct_counts_mt",
    "pass_guide_filter",
]
HEADERS = {"User-Agent": "pertctx-downloader"}


def fetch(url, dest, sha256, attempts=8):
    """Download with resume; return True if the SHA-256 matches."""
    for i in range(attempts):
        try:
            have = dest.stat().st_size if dest.exists() else 0
            h = {**HEADERS, "Range": f"bytes={have}-"} if have else HEADERS
            with requests.get(url, headers=h, stream=True, timeout=120) as r:
                if r.status_code == 416:  # already complete
                    break
                r.raise_for_status()
                mode = "ab" if have and r.status_code == 206 else "wb"
                with open(dest, mode) as fh:
                    for chunk in r.iter_content(8 * 1024 * 1024):
                        fh.write(chunk)
            break
        except (requests.RequestException, OSError) as err:
            print(f"  retry {i + 1} for {dest.name}: {err}", flush=True)
            time.sleep(30 * (i + 1))
    digest = hashlib.sha256()
    with open(dest, "rb") as fh:
        for chunk in iter(lambda: fh.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest() == sha256


def pair_of(guide_target):
    """Guide pair of a guide call, e.g. ST14_P1P2-1|ST14_P1P2-2 -> P1P2."""
    first = guide_target.split("|")[0]
    return first.rsplit("-", 1)[0].rsplit("_", 1)[-1]


def keep_targets(data, symbol_to_ens):
    """Orion symbols whose Ensembl id is a target in any of the four lines."""
    wanted = set()
    for name, path in screens(data).items():
        bulk = load_pseudobulk(path, name)
        wanted |= {t for t, c in zip(bulk.targets, bulk.is_control, strict=True) if t and not c}
    return {s: e for s, e in symbol_to_ens.items() if e in wanted}, len(wanted)


def main():
    data = load_config().paths.data_dir
    out = data / "interim" / "orion2025_hct116"
    tmp = data / "raw" / "orion2025_hct116_stream"
    out.mkdir(parents=True, exist_ok=True)
    tmp.mkdir(parents=True, exist_ok=True)

    tree = requests.get(API, headers=HEADERS, timeout=120).json()
    files = sorted(
        (f for f in tree if f["type"] == "file" and f["path"].startswith("data/HCT116_")),
        key=lambda f: int(f["path"].split("Batch")[1].split(".")[0]),
    )
    meta = next(f for f in tree if f["path"] == "metadata/gene_metadata.parquet")
    meta_path = out / "gene_metadata.parquet"
    if not fetch(FILE_URL.format(path=meta["path"]), meta_path, meta["lfs"]["oid"]):
        raise SystemExit("gene_metadata.parquet: SHA-256 mismatch")
    genes = pl.read_parquet(meta_path).sort("gene_token_id")
    n_genes = genes.height
    if genes["gene_token_id"].to_list() != list(range(n_genes)):
        raise SystemExit("gene_token_id is not 0..n-1")
    sym = genes.group_by("gene_name").agg(pl.col("ensembl_id"))
    symbol_to_ens = {
        r["gene_name"]: r["ensembl_id"][0]
        for r in sym.iter_rows(named=True)
        if len(r["ensembl_id"]) == 1
    }
    keep, n_wanted = keep_targets(data, symbol_to_ens)
    print(f"{len(files)} files; {len(keep)} of {n_wanted} four-line targets found by symbol")

    state_path, checks_path = out / "sums.npz", out / "checks.json"
    labels, sums, counts = [], None, None
    done = {}
    if state_path.exists() and checks_path.exists():
        st = np.load(state_path, allow_pickle=False)
        labels, sums, counts = list(st["labels"]), st["sums"], st["counts"]
        done = json.loads(checks_path.read_text())
    index = {lab: i for i, lab in enumerate(labels)}

    def rows_for(new_labels):
        nonlocal sums, counts
        add = [lab for lab in dict.fromkeys(new_labels) if lab not in index]
        for lab in add:
            index[lab] = len(labels)
            labels.append(lab)
        if add:
            grow = np.zeros((len(add), n_genes))
            sums = grow if sums is None else np.vstack([sums, grow])
            counts = (
                np.zeros(len(add))
                if counts is None
                else np.concatenate([counts, np.zeros(len(add))])
            )
        return np.array([index[lab] for lab in new_labels])

    limit = int(sys.argv[sys.argv.index("--limit") + 1]) if "--limit" in sys.argv else None
    for f in files:
        name = f["path"].split("/")[-1]
        if done.get(name, {}).get("processed"):
            continue
        if limit is not None and sum(v.get("processed", False) for v in done.values()) >= limit:
            print(f"stopping after {limit} files (--limit)")
            return 0
        t0 = time.time()
        local = tmp / name
        ok = fetch(FILE_URL.format(path=f["path"]), local, f["lfs"]["oid"])
        if not ok:
            local.unlink(missing_ok=True)
            done[name] = {"sha256_ok": False, "processed": False}
            checks_path.write_text(json.dumps(done, indent=1))
            raise SystemExit(f"{name}: SHA-256 mismatch (check 1.1), stopping")
        df = pl.read_parquet(local)
        df.select(META).write_parquet(out / f"cells_{name}")

        # Check 1.2: raw counts are non-negative integers.
        vals = df["gene_expression"].explode().to_numpy()
        bad = int(np.sum((vals < 0) | (vals != np.round(vals))))
        tok = df["gene_token_id"].explode().to_numpy()
        out_of_range = int(np.sum((tok < 0) | (tok >= n_genes)))

        # Profile labels: perturbed cells of kept targets by guide pair,
        # controls by guide pair and by batch. Other cells are not summed.
        gt, guide, sample = df["gene_target"], df["guide_target"], df["sample"]
        lab = []
        for g, gd, s in zip(gt, guide, sample, strict=True):
            if g == CONTROL:
                lab.append([f"ctrlguide|{gd}", f"ctrlbatch|{s}"])
            elif g in keep:
                lab.append([f"{g}_{pair_of(gd)}_{keep[g]}"])
            else:
                lab.append([])
        cell_idx = np.array([i for i, ls in enumerate(lab) for _ in ls], dtype=np.int64)
        prof_idx = rows_for([x for ls in lab for x in ls])
        if len(cell_idx):
            lens = df["gene_token_id"].list.len().to_numpy()
            indptr = np.concatenate([[0], np.cumsum(lens)])
            x = sp.csr_matrix((vals, tok, indptr), shape=(df.height, n_genes))
            ind = sp.csr_matrix(
                (np.ones(len(cell_idx)), (prof_idx, cell_idx)),
                shape=(len(labels), df.height),
            )
            sums += (ind @ x).toarray()
            counts += np.asarray(ind.sum(axis=1)).ravel()
        local.unlink()
        done[name] = {
            "sha256_ok": True,
            "processed": True,
            "cells": df.height,
            "non_integer_or_negative": bad,
            "token_out_of_range": out_of_range,
            "seconds": round(time.time() - t0),
        }
        np.savez(
            state_path.with_suffix(".tmp.npz"), labels=np.array(labels), sums=sums, counts=counts
        )
        state_path.with_suffix(".tmp.npz").replace(state_path)
        checks_path.write_text(json.dumps(done, indent=1))
        n = sum(v.get("processed", False) for v in done.values())
        print(
            f"{name}: {df.height} cells, {done[name]['seconds']} s ({n}/{len(files)})", flush=True
        )

    cells = pl.concat([pl.read_parquet(p) for p in sorted(out.glob("cells_HCT116_*.parquet"))])
    cells.write_parquet(out / "cells.parquet")
    print(f"done: {cells.height} cells, {len(labels)} profiles")
    return 0


if __name__ == "__main__":
    sys.exit(main())
