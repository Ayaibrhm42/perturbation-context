"""Baselines for predicting a perturbation response in an unseen cell line.

Each baseline predicts one line's delta profile for a perturbation. Anything a
baseline needs to fit -- a mean response, a scale factor -- is fitted on one
half of the perturbations, and every baseline is scored on the other half, so
none sees its own evaluation data.

    zero              no change. The floor: a model below this is worse than
                      saying nothing happens.
    source_mean       the average response across perturbations in the source
                      line. Carries no perturbation-specific information.
    transfer          the source line's response to the same perturbation. The
                      one that matters: its error is the interaction, so its
                      score says what the interaction costs.
    transfer_scaled   the same, rescaled by a factor fitted on the fit half,
                      in case the two lines respond with different magnitude.
    target_mean       the average response in the TARGET line. Marked [target]
                      because it uses perturbation data from the line being
                      predicted, which a zero-shot model would not have. It is
                      reported because it is known to be hard to beat.

Usage:
    python scripts/baselines.py K562=<path.h5ad> RPE1=<path.h5ad>
"""

import sys

import numpy as np

from pertctx.deltas import align, load_pseudobulk

SEED = 0


def per_row_correlation(pred, truth):
    """Pearson correlation across genes, one value per perturbation."""
    p = pred - pred.mean(axis=1, keepdims=True)
    t = truth - np.nanmean(truth, axis=1, keepdims=True)
    num = np.nansum(p * t, axis=1)
    den = np.sqrt(np.nansum(p**2, axis=1) * np.nansum(t**2, axis=1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, num / den, np.nan)


def score(pred, truth):
    """Metrics over the finite entries only; excluded genes arrive as NaN."""
    ok = np.isfinite(pred) & np.isfinite(truth)
    flat_p, flat_t = pred[ok], truth[ok]
    overall = np.nan
    if flat_p.std() > 0 and flat_t.std() > 0:
        overall = float(np.corrcoef(flat_p, flat_t)[0, 1])
    rows = per_row_correlation(pred, truth)
    return {
        "mse": float(np.nanmean((pred - truth) ** 2)),
        "r_overall": overall,
        "r_median": float(np.nanmedian(rows)),
        "frac_positive": float(np.nanmean(rows > 0)),
    }


def run_direction(src_name, tgt_name, d_src, d_tgt, mask, rng):
    """Predict the target line's deltas from the source line's."""
    n = d_src.shape[0]
    order = rng.permutation(n)
    fit, ev = order[: n // 2], order[n // 2 :]

    # Fitted quantities use the fit half only.
    src_mean = d_src[fit].mean(axis=0)
    tgt_mean = d_tgt[fit].mean(axis=0)
    num = float((d_src[fit] * d_tgt[fit]).sum())
    den = float((d_src[fit] ** 2).sum())
    scale = num / den if den > 0 else 0.0

    truth = d_tgt[ev]
    m = mask[ev]
    preds = {
        "zero": np.zeros_like(truth),
        "source_mean": np.broadcast_to(src_mean, truth.shape),
        "transfer": d_src[ev],
        "transfer_scaled": scale * d_src[ev],
        "target_mean [target]": np.broadcast_to(tgt_mean, truth.shape),
    }

    print(f"--- {src_name} -> {tgt_name}")
    print(f"    fit on {len(fit)} perturbations, scored on {len(ev)}")
    print(f"    fitted transfer scale: {scale:.3f}")
    print()
    print(f"    {'baseline':22s} {'MSE':>9s} {'r(all)':>8s} {'r(median)':>10s} {'r>0':>7s}")
    # A perturbation's own target gene is excluded, since every baseline gets
    # it right for free. It is a different column per row, so blank it with
    # NaN rather than dropping it, which would make the rows ragged.
    truth_masked = np.where(m, truth, np.nan)
    for name, pred in preds.items():
        p = np.where(m, np.asarray(pred, dtype=np.float64), np.nan)
        s = score(p, truth_masked)
        print(
            f"    {name:22s} {s['mse']:9.5f} {s['r_overall']:8.3f} "
            f"{s['r_median']:10.3f} {s['frac_positive']:7.2f}"
        )
    print()


def main(args):
    if len(args) != 2 or any("=" not in a for a in args):
        print(__doc__)
        return 1

    (n1, p1), (n2, p2) = (a.split("=", 1) for a in args)
    a = load_pseudobulk(p1, n1)
    b = load_pseudobulk(p2, n2)
    al = align(a, b)

    expressed = al.expressed
    powered = al.well_powered(100)

    print(f"genes shared        : {len(al.genes):,}")
    print(f"expressed genes     : {int(expressed.sum()):,}")
    print(f"perturbations shared: {len(al.targets):,}")
    print(f"well powered (>=100): {int(powered.sum()):,}")
    print(f"noise floor v       : {al.noise_var:.5f}")
    print()

    for label, rows in (("ALL PERTURBATIONS", slice(None)), ("WELL POWERED", powered)):
        d_a = al.delta_a[rows][:, expressed]
        d_b = al.delta_b[rows][:, expressed]
        mask = al.target_gene_mask[rows][:, expressed]
        print(f"=== {label}  ({d_a.shape[0]:,} perturbations, {d_a.shape[1]:,} expressed genes)")
        print()
        rng = np.random.default_rng(SEED)
        run_direction(n1, n2, d_a, d_b, mask, rng)
        rng = np.random.default_rng(SEED)
        run_direction(n2, n1, d_b, d_a, mask, rng)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
