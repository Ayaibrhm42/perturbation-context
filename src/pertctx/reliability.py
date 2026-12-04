"""Correcting measured correlations for measurement noise.

A pseudobulk profile is a mean over a finite number of cells, so it carries
sampling noise. Two noisy measurements of the same underlying biology
correlate less than the biology does, by a factor that depends only on how
noisy they are:

    r_observed = r_true * sqrt(reliability_a * reliability_b)

where reliability is the share of a profile's variance that is real:

    reliability = (var(observed) - noise) / var(observed)

This matters because it is easy to mistake the consequence for a finding. In
this project, cross-line correlation rose steadily with how hard a
perturbation hit, which looks like "strong perturbations are more conserved".
After correction the relationship is flat: weak perturbations were simply
measured badly. See docs/interaction-measurement.md.

The correction is only trustworthy where reliability is not tiny. Dividing by
sqrt(0.01) multiplies by ten, which amplifies noise rather than removing it,
so `disattenuate` returns NaN below `min_reliability` instead of a number that
would be quoted as if it meant something.
"""

import numpy as np

MIN_RELIABILITY = 0.25


def profile_noise(noise_var, control_cells, n_cells):
    """Noise variance of a profile averaged over n_cells.

    The noise floor is measured from control profiles, which usually pool a
    different number of cells than a perturbation does. The variance of a
    mean scales as 1/n, so the floor is rescaled by the cell-count ratio
    rather than applied to every profile unchanged.
    """
    n_cells = np.asarray(n_cells, dtype=np.float64)
    return noise_var * float(control_cells) / np.maximum(n_cells, 1.0)


def reliability(observed_var, noise):
    """Share of a profile's variance that is signal, clipped to (0, 1]."""
    observed_var = np.asarray(observed_var, dtype=np.float64)
    with np.errstate(invalid="ignore", divide="ignore"):
        rel = (observed_var - np.asarray(noise, dtype=np.float64)) / observed_var
    return np.clip(rel, 0.0, 1.0)


def disattenuate(r_observed, rel_a, rel_b, min_reliability=MIN_RELIABILITY):
    """Correlation corrected for measurement noise in both measurements.

    Returns NaN where either measurement is too unreliable to correct, since
    the correction divides by sqrt(reliability) and becomes an amplifier
    rather than an estimator as that approaches zero.
    """
    r_observed = np.asarray(r_observed, dtype=np.float64)
    factor = np.sqrt(np.asarray(rel_a, dtype=np.float64) * np.asarray(rel_b, dtype=np.float64))
    usable = (np.asarray(rel_a) >= min_reliability) & (np.asarray(rel_b) >= min_reliability)
    with np.errstate(invalid="ignore", divide="ignore"):
        corrected = np.where(factor > 0, r_observed / factor, np.nan)
    return np.clip(np.where(usable, corrected, np.nan), -1.0, 1.0)
