"""Tests for the partial Spearman correlation, on simulated data."""

import numpy as np

from pertctx.partial import boot_partial, partial_spearman

N = 3000


def test_shared_driver_alone_gives_no_partial_correlation():
    rng = np.random.default_rng(0)
    z = rng.normal(size=N)
    x = z + 0.5 * rng.normal(size=N)
    y = np.exp(z) + 0.5 * rng.normal(size=N)  # different scale, same driver
    assert abs(np.corrcoef(x, y)[0, 1]) > 0.5
    assert abs(partial_spearman(x, y, z)) < 0.06


def test_extra_shared_signal_is_found():
    rng = np.random.default_rng(1)
    z, extra = rng.normal(size=N), rng.normal(size=N)
    x = z + extra + 0.5 * rng.normal(size=N)
    y = -(3 * z + extra) + 0.5 * rng.normal(size=N)
    assert partial_spearman(x, y, z) < -0.4


def test_unaffected_by_monotone_rescaling_and_nan():
    rng = np.random.default_rng(2)
    z, extra = rng.normal(size=N), rng.normal(size=N)
    x = z + extra + rng.normal(size=N)
    y = z + extra + rng.normal(size=N)
    base = partial_spearman(x, y, z)
    assert abs(partial_spearman(np.exp(x), y**3, 5 * z) - base) < 1e-12
    x2 = x.copy()
    x2[0] = np.nan
    keep = np.arange(N) != 0
    assert abs(partial_spearman(x2, y, z) - partial_spearman(x[keep], y[keep], z[keep])) < 1e-12


def test_bootstrap_is_paired_across_predictors():
    rng = np.random.default_rng(3)
    z, x = rng.normal(size=500), rng.normal(size=500)
    y = x + rng.normal(size=500)
    out = boot_partial(x, [y, y], z, n_boot=50, seed=0)
    assert out.shape == (50, 2)
    assert np.array_equal(out[:, 0], out[:, 1])


def test_controls_for_several_variables_at_once():
    rng = np.random.default_rng(4)
    z1, z2 = rng.normal(size=N), rng.normal(size=N)
    x = z1 + z2 + 0.5 * rng.normal(size=N)
    y = z1 - z2 + 0.5 * rng.normal(size=N)
    assert abs(partial_spearman(x, y, z1)) > 0.3  # z2 still links them
    assert abs(partial_spearman(x, y, np.column_stack([z1, z2]))) < 0.06
