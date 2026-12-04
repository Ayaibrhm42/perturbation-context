"""Would HepG2-level measurement noise hide the knob's gain into RPE1?

Exploratory; the design and the reading rule are in
docs/four-line-results.md, written before this was run.

RPE1's deltas are made as noisy as HepG2's: for each perturbation and gene,
Gaussian noise is added with variance equal to how much noisier HepG2's
profile is than RPE1's. Per-profile noise is each gene's spread across control
profiles, scaled by control cells / perturbation cells. M1b and M3 are then
refitted into RPE1 from K562, Jurkat and HepG2, clean and noisy, on the same
perturbations and genes.

Usage:
    python scripts/check_hepg2_noise.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from run_four_lines import most_different, one_split, pct, screens, split  # noqa: E402

from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import align, load_pseudobulk  # noqa: E402
from pertctx.essentiality import transfer_features  # noqa: E402
from pertctx.qc import clean  # noqa: E402

SOURCES = ["K562", "Jurkat", "HepG2"]
DRAWS = 3


def gene_noise(bulk):
    """Per-gene noise variance of one control profile, and median control cells."""
    ctrl = bulk.log_expr[bulk.is_control]
    resid = ctrl - ctrl.mean(axis=0)
    var = (resid**2).sum(axis=0) / (ctrl.shape[0] - 1)
    return dict(zip(bulk.genes, var, strict=True)), float(np.median(bulk.n_cells[bulk.is_control]))


def scores(x, y, mask, ess, names):
    """L and the four model scores on the most-different quarter, per seed."""
    out = []
    for seed in range(5):
        i_fit, i_val, i_test = split(len(x), None, "random", seed)
        preds = one_split(x, y, mask, ess, names, i_fit, i_val, i_test)
        top = most_different(ess, names, i_test)
        r = i_test[top]
        out.append({m: pct(p[top], y[r], mask[r]) for m, p in preds.items()})
    return out


def main():
    data = load_config().paths.data_dir
    dm = data / "raw" / "depmap_24q4"
    paths = [dm / "CRISPRGeneEffect.csv", dm / "Gene.csv", dm / "Model.csv"]
    files = screens(data)
    rpe1 = clean(load_pseudobulk(files["RPE1"], "RPE1"))
    hep = clean(load_pseudobulk(files["HepG2"], "HepG2"))
    vr, ctrl_r = gene_noise(rpe1)
    vh, ctrl_h = gene_noise(hep)
    al_rh = align(rpe1, hep)
    hep_cells = dict(zip(al_rh.targets, al_rh.n_cells_b, strict=True))
    print(f"control cells, median: RPE1 {ctrl_r:.0f}, HepG2 {ctrl_h:.0f}")

    rows = []
    for src in SOURCES:
        b = hep if src == "HepG2" else clean(load_pseudobulk(files[src], src))
        al = align(b, rpe1)
        keep = np.array(
            [
                t in hep_cells and np.isfinite(hep_cells[t]) and np.isfinite(n)
                for t, n in zip(al.targets, al.n_cells_b, strict=True)
            ]
        )
        e = al.expressed & np.isin(al.genes, hep.genes)
        genes = al.genes[e]
        targets = [t for t, k in zip(al.targets, keep, strict=True) if k]
        x = al.delta_a[keep][:, e]
        y = al.delta_b[keep][:, e]
        mask = al.target_gene_mask[keep][:, e]
        n_r = al.n_cells_b[keep]
        n_h = np.array([hep_cells[t] for t in targets])
        noise_r = np.array([vr[g] for g in genes])[None, :] * ctrl_r / n_r[:, None]
        noise_h = np.array([vh[g] for g in genes])[None, :] * ctrl_h / n_h[:, None]
        extra = np.clip(noise_h - noise_r, 0, None)
        ess, names, _ = transfer_features(targets, src, "RPE1", *paths)
        print(
            f"{src} -> RPE1: {len(targets)} perturbations, {e.sum()} genes; "
            f"added noise variance {extra.mean():.4f} per value "
            f"(RPE1 own {noise_r.mean():.4f}, HepG2 {noise_h.mean():.4f}, "
            f"RPE1 delta variance {np.nanvar(np.where(mask, y, np.nan)):.4f})",
            flush=True,
        )
        for s in scores(x, y, mask, ess, names):
            rows.append({"source": src, "rpe1": "clean", "draw": -1, **s})
        for draw in range(DRAWS):
            rng = np.random.default_rng(100 + draw)
            y_noisy = y + rng.normal(size=y.shape) * np.sqrt(extra)
            for s in scores(x, y_noisy, mask, ess, names):
                rows.append({"source": src, "rpe1": "HepG2 noise", "draw": draw, **s})
        print(f"{src} -> RPE1 done", flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(Path("results/four_lines") / "hepg2_noise.csv", index=False)
    m = df.groupby(["source", "rpe1"]).mean(numeric_only=True).drop(columns="draw")
    m["L"] = m["M3 line"] - m["M3 all-line"]
    m["G"] = m["L"] / (m["oracle"] - m["M1b"])
    print()
    print(m.round(3).to_string())
    lc = m.xs("clean", level="rpe1").L.mean()
    ln = m.xs("HepG2 noise", level="rpe1").L.mean()
    print()
    print(f"mean L, clean RPE1        : {lc:+.2f}")
    print(f"mean L, HepG2-noise RPE1  : {ln:+.2f}  ({ln / lc:.0%} of clean)")
    if ln <= lc / 2:
        verdict = "noise explains the HepG2 result"
    elif ln >= 2 * lc / 3:
        verdict = "noise is not the explanation"
    else:
        verdict = "in between: partly"
    print(f"-> {verdict}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
