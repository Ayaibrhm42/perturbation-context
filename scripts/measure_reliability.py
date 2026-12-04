"""How much of the measured cross-line agreement is hidden by measurement noise?

Raw cross-line correlation rises steadily with how hard a perturbation hit,
which reads as "strong perturbations are more conserved". This checks whether
that survives correcting for measurement noise, using the noise floor measured
from control profiles and rescaled by each perturbation's cell count.

Two things are reported:

  * correlation by response-strength quartile, before and after correction.
    If the relationship is an artefact of signal-to-noise, the corrected
    column is flat.
  * cross-line agreement with each gene's mean response removed, which is the
    shared stress and proliferation program. If the agreement is really that
    program, removing it should collapse the correlation.

Usage:
    python scripts/measure_reliability.py <screen_a.h5ad> <screen_b.h5ad>
"""

import sys

import numpy as np

from pertctx.deltas import align, load_pseudobulk
from pertctx.metrics import per_row_correlation
from pertctx.reliability import MIN_RELIABILITY, disattenuate, profile_noise, reliability

QUARTILE_NAMES = ["weakest", "2nd", "3rd", "strongest"]


def pooled_correlation(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    return float(np.corrcoef(x[ok], y[ok])[0, 1]) if ok.sum() > 1 else np.nan


def main(path_a, path_b):
    a_bulk, b_bulk = load_pseudobulk(path_a), load_pseudobulk(path_b)
    al = align(a_bulk, b_bulk)

    expressed = al.expressed
    mask = al.target_gene_mask[:, expressed]
    a = np.where(mask, al.delta_a[:, expressed], np.nan)
    b = np.where(mask, al.delta_b[:, expressed], np.nan)

    print(f"screens        : {a_bulk.name} vs {b_bulk.name}")
    print(f"perturbations  : {a.shape[0]:,}   expressed genes: {a.shape[1]:,}")

    ctrl_a = float(np.median(a_bulk.n_cells[a_bulk.is_control]))
    ctrl_b = float(np.median(b_bulk.n_cells[b_bulk.is_control]))
    noise_a = profile_noise(al.noise_var_a, ctrl_a, al.n_cells_a)
    noise_b = profile_noise(al.noise_var_b, ctrl_b, al.n_cells_b)
    print(
        f"noise floor    : A {al.noise_var_a:.5f} over {ctrl_a:.0f} control cells, "
        f"B {al.noise_var_b:.5f} over {ctrl_b:.0f}"
    )
    print(
        f"cells per pert : A median {np.median(al.n_cells_a):.0f}, "
        f"B median {np.median(al.n_cells_b):.0f}"
    )

    rel_a = reliability(np.nanvar(a, axis=1), noise_a)
    rel_b = reliability(np.nanvar(b, axis=1), noise_b)
    r_obs = per_row_correlation(a, b)
    r_cor = disattenuate(r_obs, rel_a, rel_b)

    strength = np.sqrt(np.nanmean(b**2, axis=1))
    ok = np.isfinite(r_obs) & np.isfinite(strength)
    cuts = np.quantile(strength[ok], [0.25, 0.5, 0.75])
    bins = np.digitize(strength, cuts)

    print()
    print(
        "  Correlation is corrected only where both lines reach reliability "
        f"{MIN_RELIABILITY}; below that"
    )
    print("  the correction divides by a small number and amplifies noise instead of removing it.")
    print()
    print(
        f"  {'strength quartile':20s} {'n':>6s} {'reliability':>12s} "
        f"{'r observed':>12s} {'r corrected':>13s} {'n corrected':>12s}"
    )
    for i, name in enumerate(QUARTILE_NAMES):
        sel = ok & (bins == i)
        got = np.isfinite(r_cor[sel])
        corrected = f"{np.median(r_cor[sel][got]):+.3f}" if got.any() else "--"
        print(
            f"  {name:20s} {sel.sum():6d} "
            f"{np.median(np.sqrt(rel_a[sel] * rel_b[sel])):12.2f} "
            f"{np.median(r_obs[sel]):+12.3f} {corrected:>13s} {int(got.sum()):12d}"
        )

    both = ok & np.isfinite(r_cor)
    print()
    print(
        f"  correlation of agreement with response strength, observed : "
        f"{np.corrcoef(r_obs[ok], strength[ok])[0, 1]:+.3f}"
    )
    print(
        f"  the same after correction, on correctable perturbations    : "
        f"{np.corrcoef(r_cor[both], strength[both])[0, 1]:+.3f}"
    )

    # The shared stress and proliferation program, removed per line.
    a_c = a - np.nanmean(a, axis=0)
    b_c = b - np.nanmean(b, axis=0)
    rows_raw = per_row_correlation(a, b)
    rows_res = per_row_correlation(a_c, b_c)
    finite = lambda z: z[np.isfinite(z)]  # noqa: E731
    print()
    print("  Removing each gene's mean response (the shared stress program):")
    print(
        f"    pooled correlation            : {pooled_correlation(a, b):+.3f} "
        f"-> {pooled_correlation(a_c, b_c):+.3f}"
    )
    print(
        f"    median per-perturbation       : {np.median(finite(rows_raw)):+.3f} "
        f"-> {np.median(finite(rows_res)):+.3f}"
    )
    print(
        f"    share positive                : {100 * (finite(rows_raw) > 0).mean():.0f}%"
        f" -> {100 * (finite(rows_res) > 0).mean():.0f}%"
    )
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    sys.exit(main(sys.argv[1], sys.argv[2]))
