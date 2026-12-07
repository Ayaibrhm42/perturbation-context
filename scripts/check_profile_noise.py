"""Would HepG2's low cell counts hide a DepMap match like RPE1's?

Exploratory; the reading rule is in docs/four-line-results.md, written before
this was run. RPE1's profiles are made as noisy as HepG2's (per perturbation
and gene, as in check_hepg2_noise.py) and Spearman(response size, RPE1
Chronos - all-line Chronos) is recomputed. Side check: the same correlation
within HepG2, split at 70 cells per perturbation, and the same split in the
other three lines for comparison (first run inline; added here on
7 December 2026 so it can be reproduced).

Usage:
    python scripts/check_profile_noise.py
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from check_depmap_profiles import response_size  # noqa: E402
from check_hepg2_noise import gene_noise  # noqa: E402
from check_profile_uncertainty import boot, spearman  # noqa: E402
from run_four_lines import screens  # noqa: E402
from run_programs import CUT, one_row_per_target  # noqa: E402

from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import load_pseudobulk  # noqa: E402
from pertctx.essentiality import (  # noqa: E402
    ensembl_to_entrez,
    essentiality,
    line_models,
    load_gene_effect,
)
from pertctx.programs import own_target_masked  # noqa: E402
from pertctx.qc import clean  # noqa: E402

DRAWS = 3
MIN_CELLS = 70


def ci(size, resid):
    lo, hi = np.percentile(boot(size, resid, np.random.default_rng(0)), [2.5, 97.5])
    return f"{spearman(size, resid):+.3f} [{lo:+.3f}, {hi:+.3f}]"


def main():
    data = load_config().paths.data_dir
    dm = data / "raw" / "depmap_24q4"
    ge = load_gene_effect(dm / "CRISPRGeneEffect.csv")
    e2z = ensembl_to_entrez(dm / "Gene.csv")
    files = screens(data)
    rpe1 = clean(load_pseudobulk(files["RPE1"], "RPE1"))
    hep = clean(load_pseudobulk(files["HepG2"], "HepG2"))
    vr, ctrl_r = gene_noise(rpe1)
    vh, ctrl_h = gene_noise(hep)

    rows_h = one_row_per_target(hep)
    hep_cells = dict(zip(hep.targets[rows_h], hep.n_cells[rows_h], strict=True))
    rows_r = one_row_per_target(rpe1)
    rows_r = np.array([i for i in rows_r if rpe1.targets[i] in hep_cells])
    targets = rpe1.targets[rows_r]

    base = rpe1.log_expr[rpe1.is_control].mean(axis=0)
    cols = np.flatnonzero((base > CUT) & np.isin(rpe1.genes, hep.genes))
    genes = rpe1.genes[cols]
    delta = own_target_masked(rpe1.log_expr[rows_r] - base, targets, rpe1.genes)[:, cols]
    n_r = rpe1.n_cells[rows_r]
    n_h = np.array([hep_cells[t] for t in targets])
    noise_r = np.array([vr[g] for g in genes])[None, :] * ctrl_r / n_r[:, None]
    noise_h = np.array([vh[g] for g in genes])[None, :] * ctrl_h / n_h[:, None]
    extra = np.clip(noise_h - noise_r, 0, None)

    resid = essentiality(
        targets, ge, e2z, line_models(dm / "Model.csv", ge, "RPE1")
    ) - essentiality(targets, ge, e2z)
    ok = np.isfinite(resid) & np.isfinite(n_r)
    print(f"RPE1 perturbations also in HepG2: {ok.sum()}, genes: {len(cols)}")
    print(f"mean noise per value: RPE1 {noise_r.mean():.4f}, HepG2 {noise_h.mean():.4f}")

    size_clean = np.nanmean(delta**2, axis=1) - noise_r.mean(axis=1)
    print(f"\nRPE1 clean      : {ci(size_clean[ok], resid[ok])}")
    rhos = []
    for draw in range(DRAWS):
        rng = np.random.default_rng(100 + draw)
        noisy = delta + rng.normal(size=delta.shape) * np.sqrt(extra)
        size = np.nanmean(noisy**2, axis=1) - (noise_r + extra).mean(axis=1)
        rhos.append(spearman(size[ok], resid[ok]))
        print(f"RPE1 HepG2 noise: {ci(size[ok], resid[ok])}  (draw {draw})")
    rc, rn = abs(spearman(size_clean[ok], resid[ok])), abs(np.mean(rhos))
    print(f"\n|rho| clean {rc:.3f}, noisy {rn:.3f} ({rn / rc:.0%})")
    if rn <= rc / 2:
        verdict = "noise explains HepG2's weak match"
    elif rn >= 2 * rc / 3:
        verdict = "noise is not the explanation"
    else:
        verdict = "in between: partly"
    print(f"-> {verdict}")

    print(f"\nSide check, split at {MIN_CELLS} cells (not read against a rule):")
    lines = {"HepG2": hep, "RPE1": rpe1}
    for name in ("K562", "Jurkat"):
        lines[name] = clean(load_pseudobulk(files[name], name))
    for name in ("RPE1", "HepG2", "K562", "Jurkat"):
        p = lines[name]
        rows = one_row_per_target(p)
        n_of = dict(zip(p.targets[rows], p.n_cells[rows], strict=True))
        t, size = response_size(p)
        res = essentiality(t, ge, e2z, line_models(dm / "Model.csv", ge, name)) - essentiality(
            t, ge, e2z
        )
        cells = np.array([n_of[x] for x in t])
        for label, sel in (
            (f">= {MIN_CELLS}", cells >= MIN_CELLS),
            (f"< {MIN_CELLS}", cells < MIN_CELLS),
        ):
            s = sel & np.isfinite(res) & np.isfinite(size)
            print(f"  {name:6s} cells {label:5s} n={s.sum():5d}  {ci(size[s], res[s])}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
