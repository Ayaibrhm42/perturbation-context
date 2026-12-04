"""Tests for the noise-corrected capture measure, on simulated data."""

import numpy as np

from pertctx.capture import captured

N, G = 600, 300
V = 0.4  # noise variance per value


def simulate(seed):
    rng = np.random.default_rng(seed)
    shared = rng.normal(size=(N, G))
    specific = rng.normal(scale=np.sqrt(0.5), size=(N, G))
    y_t = 2.0 * shared + specific + rng.normal(scale=np.sqrt(V), size=(N, G))
    y_s = shared + rng.normal(scale=np.sqrt(V), size=(N, G))
    return shared, specific, y_t, y_s, np.full((N, G), V)


def test_perfect_prediction_captures_everything():
    shared, specific, y_t, y_s, v = simulate(0)
    out = captured(y_t, 2.0 * shared + specific, 0.0, v, v, np.ones_like(y_t, bool))
    assert abs(out["captured"] - 1.0) < 0.02


def test_rescaled_source_captures_the_shared_part_despite_a_scale_difference():
    shared, specific, y_t, y_s, v = simulate(1)
    # p = 2 y_s: right scale, carries 4x the source noise, misses `specific`.
    out = captured(y_t, 2.0 * y_s, 2.0, v, v, np.ones_like(y_t, bool))
    assert abs(out["captured"] - 4.0 / 4.5) < 0.02


def test_predicting_zero_captures_nothing():
    shared, specific, y_t, y_s, v = simulate(2)
    out = captured(y_t, 0.0, 0.0, v, v, np.ones_like(y_t, bool))
    assert abs(out["captured"]) < 1e-12


def test_mask_and_nan_are_ignored():
    shared, specific, y_t, y_s, v = simulate(3)
    mask = np.ones_like(y_t, bool)
    mask[:, 0] = False
    y_t = y_t.copy()
    y_t[1, 1] = np.nan
    assert captured(y_t, 0.0, 0.0, v, v, mask)["n"] == N * G - N - 1
