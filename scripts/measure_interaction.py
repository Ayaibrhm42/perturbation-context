"""Measure the cell-line x perturbation interaction in Replogle 2022.

Decomposes the perturbation response into a conserved component and a
cell-line-specific (interaction) component, and subtracts a noise floor
estimated from the control observations.

Read-only; takes both file paths as arguments.

    d_K = s + i + e_K        d_R = s - i + e_R
    half_sum  = (d_K + d_R)/2 = s + (e_K + e_R)/2   -> var(s) + v/2
    half_diff = (d_K - d_R)/2 = i + (e_K - e_R)/2   -> var(i) + v/2

where v = per-observation noise variance, estimated from the spread of
control observations around the control mean.
"""

import sys

import anndata as ad
import numpy as np


def target_of(obs_name):
    """Trailing ENSG id of an obs label, e.g. 10023_ZC3H18_P1P2_ENSG00000158545."""
    last = obs_name.rsplit("_", 1)[-1]
    return last if last.startswith("ENSG") else None


def load(path):
    a = ad.read_h5ad(path)
    X = np.asarray(a.X, dtype=np.float64)
    # Raw-scale pseudobulk -> log space, so differences are log fold changes.
    L = np.log1p(X)
    ctrl = a.obs["core_control"].to_numpy().astype(bool)
    targets = np.array([target_of(i) for i in a.obs.index], dtype=object)
    cells = a.obs["num_cells_filtered"].to_numpy(dtype=np.float64)
    return {
        "L": L,
        "ctrl": ctrl,
        "targets": targets,
        "cells": cells,
        "genes": np.asarray(a.var.index),
        "name": path.split("/")[-1],
    }


def main(p_k, p_r):
    K, R = load(p_k), load(p_r)

    # --- shared genes, in a common order
    genes = np.array(sorted(set(K["genes"]) & set(R["genes"])))
    gi_k = {g: i for i, g in enumerate(K["genes"])}
    gi_r = {g: i for i, g in enumerate(R["genes"])}
    k_cols = np.array([gi_k[g] for g in genes])
    r_cols = np.array([gi_r[g] for g in genes])

    # --- control mean profile per line (the baseline we difference against)
    base_k = K["L"][K["ctrl"]][:, k_cols].mean(axis=0)
    base_r = R["L"][R["ctrl"]][:, r_cols].mean(axis=0)

    # --- noise floor v: controls have no true effect, so their spread is noise
    ck = K["L"][K["ctrl"]][:, k_cols] - base_k
    cr = R["L"][R["ctrl"]][:, r_cols] - base_r
    n_k, n_r = ck.shape[0], cr.shape[0]
    # unbiased for having subtracted the mean of the same rows
    v_k = (ck**2).sum() / (ck.size - ck.shape[1]) if n_k > 1 else np.nan
    v_r = (cr**2).sum() / (cr.size - cr.shape[1]) if n_r > 1 else np.nan
    v = (v_k + v_r) / 2

    # --- shared perturbation targets (single-target, non-control rows)
    t_k = {t: i for i, t in enumerate(K["targets"]) if t and not K["ctrl"][i]}
    t_r = {t: i for i, t in enumerate(R["targets"]) if t and not R["ctrl"][i]}
    shared_t = sorted(set(t_k) & set(t_r))

    rows_k = np.array([t_k[t] for t in shared_t])
    rows_r = np.array([t_r[t] for t in shared_t])

    d_k = K["L"][np.ix_(rows_k, k_cols)] - base_k
    d_r = R["L"][np.ix_(rows_r, r_cols)] - base_r

    half_sum = (d_k + d_r) / 2.0
    half_diff = (d_k - d_r) / 2.0

    # --- mask out each perturbation's own target gene (trivially conserved)
    gpos = {g: j for j, g in enumerate(genes)}
    mask = np.ones_like(d_k, dtype=bool)
    n_masked = 0
    for row, t in enumerate(shared_t):
        j = gpos.get(t)
        if j is not None:
            mask[row, j] = False
            n_masked += 1

    def report(label, hs, hd, dk, dr):
        var_hs = hs.var()
        var_hd = hd.var()
        var_s = var_hs - v / 2
        var_i = var_hd - v / 2
        total = var_s + var_i + v
        print(f"  --- {label}")
        print(f"    values                 : {hs.size:,}")
        print(f"    var(half-sum)  raw     : {var_hs:.5f}")
        print(f"    var(half-diff) raw     : {var_hd:.5f}")
        print(f"    noise floor v          : {v:.5f}  (K562 {v_k:.5f} / RPE1 {v_r:.5f})")
        print(f"    var(conserved)  s      : {var_s:.5f}")
        print(f"    var(interaction) i     : {var_i:.5f}")
        if var_s > 0 and var_i > 0:
            print(f"    ratio  i/s             : {var_i / var_s:.3f}")
        if total > 0:
            print(f"    share conserved        : {100 * var_s / total:.1f}%")
            print(f"    share interaction      : {100 * var_i / total:.1f}%")
            print(f"    share noise            : {100 * v / total:.1f}%")
        # how much of the diff survives the noise floor
        print(f"    var(half-diff) - v/2   : {100 * var_i / var_hd:.1f}% of raw half-diff is real")
        # per-line delta correlation across all values
        cc = np.corrcoef(dk.ravel(), dr.ravel())[0, 1]
        print(f"    corr(d_K562, d_RPE1)   : {cc:.3f}")

    print(f"=== genes shared        : {len(genes):,}")
    print(f"=== targets shared      : {len(shared_t):,}")
    print(f"=== control rows        : K562 {n_k}, RPE1 {n_r}")
    print(f"=== target genes masked : {n_masked}")
    print(
        f"=== cells/pert (shared) : K562 median "
        f"{np.nanmedian(K['cells'][rows_k]):.0f}, RPE1 median "
        f"{np.nanmedian(R['cells'][rows_r]):.0f}"
    )
    print()

    print("ALL shared genes")
    report("all genes, target gene masked", half_sum[mask], half_diff[mask], d_k, d_r)
    print()

    # --- expressed-gene subset: low-expression genes are mostly noise
    expr = (base_k > np.log1p(0.5)) & (base_r > np.log1p(0.5))
    print(
        f"EXPRESSED subset ({expr.sum():,} of {len(genes):,} genes, "
        f"control mean > 0.5 in both lines)"
    )
    m2 = mask & expr[None, :]
    report(
        "expressed genes, target masked", half_sum[m2], half_diff[m2], d_k[:, expr], d_r[:, expr]
    )
    print()

    # --- well-powered perturbations only
    good = (K["cells"][rows_k] >= 100) & (R["cells"][rows_r] >= 100)
    print(
        f"WELL-POWERED subset ({good.sum():,} of {len(shared_t):,} "
        f"perturbations with >=100 cells in both lines)"
    )
    m3 = mask[good][:, expr]
    report(
        "expressed genes, >=100 cells, target masked",
        half_sum[good][:, expr][m3],
        half_diff[good][:, expr][m3],
        d_k[good][:, expr],
        d_r[good][:, expr],
    )


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
