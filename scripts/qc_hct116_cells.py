"""Mark every HCT116 cell by each cleaning rule, and run the doublet test.

Rules 3, 4 and 5 of docs/qc-rules.md, sensitivity analyses S1, S2 and S4,
under Amendment 1: no cell is deleted. Each rule becomes a column saying
whether the cell passes, and the table keeps all 3,409,169 cells.

  * rule 3: per batch, factor = (mean over batches of each batch's mean UMI
    per non-targeting cell) / (this batch's mean); adjusted UMI below 3,000
    fails;
  * rule 4: 16% or more mitochondrial UMI fails;
  * rule 5, UMI ceiling: log UMI more than 3 raw MADs above the batch median
    log UMI. Whether it is primary is decided by the doublet test below;
  * S1 (OSCA): per batch, 3 MADs scaled by 1.4826 (R's mad()) low on log UMI
    and log genes, high on mitochondrial %;
  * S2 (sc-best-practices): per batch, 5 raw MADs either side on log UMI and
    log genes; mitochondrial % fails only if over 3 raw MADs above the median
    and above 8%;
  * S4: batches 96, 18, 66, 7, 8, 54 and 89 (checks 1.6 and 1.10).

Doublet test (rule 5), on cells passing rules 3 and 4: a cell is high-UMI if
its UMI is more than twice its batch median. For each guide pair with at
least 25 cells in each stratum, the remaining fraction of the target is its
mean per-cell CP10k over the same quantity in non-targeting cells of the
same stratum. Doublets matter if the median of (high-UMI minus other) is
above 0.05 and a Wilcoxon signed-rank test gives p < 0.01.

Reads <data_dir>/raw/orion2025_hct116/. Writes to
<data_dir>/interim/orion2025_hct116/qc/: cells.parquet (one row per cell),
nt_strata.npz (non-targeting CP10k sums per stratum), doublet_test.csv and
doublet_test.json. Resumes per file.

Usage:
    python scripts/qc_hct116_cells.py
"""

import json
import sys

import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp
from scipy.stats import wilcoxon

from pertctx.config import load_config

CONTROL = "Non-Targeting"
UMI_FLOOR = 3000
MITO_CEILING = 16.0
CEILING_MADS = 3
MIN_CELLS = 25
DOUBLET_MEDIAN = 0.05
DOUBLET_P = 0.01
S4_BATCHES = [96, 18, 66, 7, 8, 54, 89]
META = [
    "cell_barcode",
    "sample",
    "guide_target",
    "gene_target",
    "total_counts",
    "n_genes_by_counts",
    "pct_counts_mt",
]


def pair_of(guide_target):
    """Guide pair of a guide call, e.g. ST14_P1P2-1|ST14_P1P2-2 -> P1P2."""
    return guide_target.split("|")[0].rsplit("-", 1)[0].rsplit("_", 1)[-1]


def mad_bounds(x, groups, k, scale=1.0):
    """Per-group median and k * MAD (times scale), broadcast to each row."""
    df = pd.DataFrame({"x": x, "g": groups})
    med = df.groupby("g")["x"].transform("median")
    mad = (df["x"] - med).abs().groupby(df["g"]).transform("median") * scale
    return med.to_numpy(), (k * mad).to_numpy()


def flags(cells):
    """Pass/fail columns for every rule; nothing is removed."""
    c = cells
    batch = c["sample"].to_numpy()
    umi = c["total_counts"].to_numpy(float)
    ngenes = c["n_genes_by_counts"].to_numpy(float)
    mito = c["pct_counts_mt"].to_numpy(float)
    nt = (c["gene_target"] == CONTROL).to_numpy()

    nt_mean = pd.Series(umi[nt]).groupby(batch[nt]).mean()
    factor = (nt_mean.mean() / nt_mean).reindex(batch).to_numpy()
    out = pd.DataFrame(index=c.index)
    out["umi_adjusted"] = umi * factor
    out["pass_r3_umi"] = out["umi_adjusted"] >= UMI_FLOOR
    out["pass_r4_mito"] = mito < MITO_CEILING

    lu, lg = np.log(umi), np.log(ngenes)
    med, dev = mad_bounds(lu, batch, CEILING_MADS)
    out["pass_r5_ceiling"] = lu <= med + dev
    out["high_umi"] = umi > 2 * pd.Series(umi).groupby(batch).transform("median").to_numpy()

    m1, d1 = mad_bounds(lu, batch, 3, 1.4826)
    g1, e1 = mad_bounds(lg, batch, 3, 1.4826)
    t1, f1 = mad_bounds(mito, batch, 3, 1.4826)
    out["pass_s1_osca"] = (lu >= m1 - d1) & (lg >= g1 - e1) & (mito <= t1 + f1)

    m2, d2 = mad_bounds(lu, batch, 5)
    g2, e2 = mad_bounds(lg, batch, 5)
    t2, f2 = mad_bounds(mito, batch, 3)
    out["pass_s2_best_practices"] = (
        (np.abs(lu - m2) <= d2) & (np.abs(lg - g2) <= e2) & ~((mito > t2 + f2) & (mito > 8))
    )
    num = pd.Series(batch).str.rsplit("Batch", n=1).str[-1].astype(int).to_numpy()
    out["pass_s4_batches"] = ~np.isin(num, S4_BATCHES)
    return out


def main():
    data = load_config().paths.data_dir
    raw = data / "raw" / "orion2025_hct116"
    out = data / "interim" / "orion2025_hct116" / "qc"
    out.mkdir(parents=True, exist_ok=True)
    files = sorted(
        (raw / "data").glob("HCT116_*.parquet"),
        key=lambda p: int(p.stem.split("Batch")[1]),
    )
    genes = pl.read_parquet(raw / "metadata" / "gene_metadata.parquet").sort("gene_token_id")
    n_genes = genes.height
    if genes["gene_token_id"].to_list() != list(range(n_genes)):
        raise SystemExit("gene_token_id is not 0..n-1: stop (docs/qc-rules.md)")
    sym = genes.group_by("gene_name").agg(pl.col("gene_token_id"))
    token_of = {r[0]: r[1][0] for r in sym.iter_rows() if len(r[1]) == 1}

    # Pass 1: metadata of every cell, flags from it.
    meta = pl.concat([pl.read_parquet(f, columns=META) for f in files])
    cells = pd.DataFrame({k: meta[k].to_numpy() for k in META})  # no pyarrow
    del meta
    print(f"{len(cells):,} cells, {cells['sample'].nunique()} batches", flush=True)
    fl = flags(cells)
    cells = pd.concat([cells, fl], axis=1)
    cells["pair"] = [pair_of(g) for g in cells["guide_target"]]
    cells["target_token"] = cells["gene_target"].map(token_of).astype(float)  # NaN: none
    cells.loc[cells["gene_target"] == CONTROL, "target_token"] = np.nan
    r34 = (cells["pass_r3_umi"] & cells["pass_r4_mito"]).to_numpy()

    # Pass 2: per file, each cell's target UMI and per-cell CP10k sums over
    # non-targeting cells that pass rules 3-4, split by high-UMI stratum.
    part = out / "parts"
    part.mkdir(exist_ok=True)
    offset = 0
    for f in files:
        n = pl.scan_parquet(f).select(pl.len()).collect().item()
        dest = part / f"{f.stem}.npz"
        if dest.exists():
            offset += n
            continue
        df = pl.read_parquet(f, columns=["gene_token_id", "gene_expression", "total_counts"])
        tok = df["gene_token_id"].explode().to_numpy().astype(np.int32)
        val = df["gene_expression"].explode().to_numpy().astype(np.float32)
        indptr = np.concatenate([[0], np.cumsum(df["gene_token_id"].list.len().to_numpy())])
        x = sp.csr_matrix((val, tok, indptr), shape=(n, n_genes))
        sl = slice(offset, offset + n)
        tt = cells["target_token"].iloc[sl].to_numpy()
        has = np.isfinite(tt)
        target_umi = np.full(n, np.nan)
        rows = np.flatnonzero(has)
        target_umi[rows] = np.asarray(x[rows, tt[has].astype(int)]).ravel()
        nt = (cells["gene_target"].iloc[sl] == CONTROL).to_numpy() & r34[sl]
        hi = cells["high_umi"].iloc[sl].to_numpy()
        scale = 1e4 / df["total_counts"].to_numpy().astype(float)
        sums = np.vstack(
            [
                np.asarray((sp.diags(scale[r]) @ x[r]).sum(axis=0)).ravel()
                for r in (np.flatnonzero(nt & ~hi), np.flatnonzero(nt & hi))
            ]
        )
        ns = np.array([(nt & ~hi).sum(), (nt & hi).sum()])
        np.savez(dest, target_umi=target_umi, nt_sums=sums, nt_n=ns)
        offset += n
        print(f"{f.stem}: {n:,} cells", flush=True)

    target_umi, nt_sums, nt_n = [], np.zeros((2, n_genes)), np.zeros(2)
    for f in files:
        z = np.load(part / f"{f.stem}.npz")
        target_umi.append(z["target_umi"])
        nt_sums += z["nt_sums"]
        nt_n += z["nt_n"]
    cells["target_umi"] = np.concatenate(target_umi)
    if len(cells) != len(cells["target_umi"]):
        raise SystemExit("cell count mismatch between passes: stop")
    np.savez(out / "nt_strata.npz", sums=nt_sums, n=nt_n)
    pl.DataFrame({k: cells[k].to_numpy() for k in cells.columns}).write_parquet(
        out / "cells.parquet"
    )

    # Doublet test.
    nt_cp10k = nt_sums / nt_n[:, None]  # row 0 other, row 1 high-UMI
    c = cells[r34 & cells["target_token"].notna().to_numpy()].copy()
    c["target_cp10k"] = c["target_umi"] / c["total_counts"] * 1e4
    g = c.groupby(["guide_target", "high_umi"]).agg(
        n=("target_cp10k", "size"),
        cp10k=("target_cp10k", "mean"),
        token=("target_token", "first"),
    )
    g = g.unstack("high_umi")
    ok = (g[("n", False)] >= MIN_CELLS) & (g[("n", True)] >= MIN_CELLS)
    g = g[ok]
    tok = g[("token", False)].astype(int).to_numpy()
    base_o, base_h = nt_cp10k[0, tok], nt_cp10k[1, tok]
    keep = (base_o > 0) & (base_h > 0)
    res = pd.DataFrame(
        {
            "n_other": g[("n", False)].to_numpy()[keep],
            "n_high": g[("n", True)].to_numpy()[keep],
            "remaining_other": g[("cp10k", False)].to_numpy()[keep] / base_o[keep],
            "remaining_high": g[("cp10k", True)].to_numpy()[keep] / base_h[keep],
        },
        index=g.index[keep],
    )
    res["difference"] = res["remaining_high"] - res["remaining_other"]
    res.to_csv(out / "doublet_test.csv")
    med = float(res["difference"].median())
    p = float(wilcoxon(res["difference"]).pvalue)
    matters = med > DOUBLET_MEDIAN and p < DOUBLET_P
    summary = {
        "guide_pairs_tested": len(res),
        "guide_pairs_without_target_expression_in_controls": int((~keep).sum()),
        "median_remaining_other": float(res["remaining_other"].median()),
        "median_remaining_high": float(res["remaining_high"].median()),
        "median_difference": med,
        "wilcoxon_p": p,
        "doublets_matter": bool(matters),
        "ceiling": "primary" if matters else "sensitivity only (S3)",
    }
    (out / "doublet_test.json").write_text(json.dumps(summary, indent=1))
    for k, v in summary.items():
        print(f"{k}: {v}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
