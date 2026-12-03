"""Scoring for predicted perturbation responses.

Shared by the baselines and the models so both are measured by identical code.

Entries excluded from scoring arrive as NaN rather than being dropped, because
the gene excluded differs per perturbation (each perturbation's own target),
which would otherwise make the rows ragged.
"""

import numpy as np


def per_row_correlation(pred, truth):
    """Pearson correlation across genes, one value per perturbation."""
    p = pred - np.nanmean(pred, axis=1, keepdims=True)
    t = truth - np.nanmean(truth, axis=1, keepdims=True)
    num = np.nansum(p * t, axis=1)
    den = np.sqrt(np.nansum(p**2, axis=1) * np.nansum(t**2, axis=1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, num / den, np.nan)


def score(pred, truth):
    """MSE, pooled correlation, median per-perturbation correlation.

    A prediction that is constant across genes has no pooled or per-row
    correlation; those come back as NaN rather than as a misleading zero.
    """
    pred = np.asarray(pred, dtype=np.float64)
    truth = np.asarray(truth, dtype=np.float64)
    ok = np.isfinite(pred) & np.isfinite(truth)
    flat_p, flat_t = pred[ok], truth[ok]

    overall = np.nan
    if flat_p.size > 1 and flat_p.std() > 0 and flat_t.std() > 0:
        overall = float(np.corrcoef(flat_p, flat_t)[0, 1])

    rows = per_row_correlation(pred, truth)
    finite = rows[np.isfinite(rows)]
    return {
        "mse": float(np.nanmean((pred - truth) ** 2)),
        "r_overall": overall,
        # Reported over the perturbations with a defined correlation, so a
        # constant prediction gives NaN rather than a flattering zero.
        "r_median": float(np.median(finite)) if finite.size else np.nan,
        "frac_positive": float(np.mean(finite > 0)) if finite.size else np.nan,
    }


def variance_explained(pred, truth):
    """Fraction of squared error removed relative to predicting zero.

    Negative means the prediction is worse than saying nothing happened, which
    is the comparison that matters here: several reasonable-looking baselines
    are worse than zero on this task.
    """
    pred = np.asarray(pred, dtype=np.float64)
    truth = np.asarray(truth, dtype=np.float64)
    resid = float(np.nanmean((pred - truth) ** 2))
    base = float(np.nanmean(truth**2))
    return 1.0 - resid / base if base > 0 else np.nan


HEADER = f"{'model':26s} {'MSE':>9s} {'vs zero':>8s} {'r(all)':>8s} {'r(med)':>8s} {'r>0':>6s}"


def format_row(name, pred, truth):
    s = score(pred, truth)
    ve = variance_explained(pred, truth)
    return (
        f"{name:26s} {s['mse']:9.5f} {100 * ve:7.1f}% "
        f"{s['r_overall']:8.3f} {s['r_median']:8.3f} {s['frac_positive']:6.2f}"
    )
