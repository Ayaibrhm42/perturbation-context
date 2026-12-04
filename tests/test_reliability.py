"""Tests for the noise correction.

The round-trip test is the important one: noise is added to a known signal at
a known level, and the correction has to recover the correlation the signal
had before the noise was added. Without that, the correction is just an
unverified division.
"""

import numpy as np
import pytest

from pertctx.reliability import (
    MIN_RELIABILITY,
    disattenuate,
    profile_noise,
    reliability,
)


def test_noise_scales_with_one_over_cell_count():
    """Twice the cells, half the noise; the control count is the reference."""
    assert profile_noise(0.01, 100, 100) == pytest.approx(0.01)
    assert profile_noise(0.01, 100, 200) == pytest.approx(0.005)
    assert profile_noise(0.01, 100, 50) == pytest.approx(0.02)


def test_noise_does_not_divide_by_zero_cells():
    assert np.isfinite(profile_noise(0.01, 100, 0))


def test_reliability_anchors():
    assert reliability(1.0, 0.0) == pytest.approx(1.0)  # noiseless
    assert reliability(1.0, 0.5) == pytest.approx(0.5)
    assert reliability(1.0, 1.0) == pytest.approx(0.0)  # all noise
    assert reliability(1.0, 2.0) == pytest.approx(0.0)  # clipped, never negative


def test_perfect_reliability_leaves_the_correlation_alone():
    assert disattenuate(0.42, 1.0, 1.0) == pytest.approx(0.42)


def test_correction_raises_an_attenuated_correlation():
    assert disattenuate(0.25, 0.5, 0.5) == pytest.approx(0.5)


def test_correction_is_withheld_where_reliability_is_tiny():
    """Dividing by sqrt(0.01) multiplies by ten; that is not an estimate."""
    assert np.isnan(disattenuate(0.3, 0.01, 0.9))
    assert np.isnan(disattenuate(0.3, 0.9, 0.01))
    assert np.isfinite(disattenuate(0.3, 0.9, 0.9))


def test_correction_never_exceeds_one():
    assert disattenuate(0.9, 0.3, 0.3) == pytest.approx(1.0)


def test_threshold_is_the_documented_default():
    assert np.isnan(disattenuate(0.3, MIN_RELIABILITY - 0.01, 1.0))
    assert np.isfinite(disattenuate(0.3, MIN_RELIABILITY, 1.0))


def test_recovers_a_known_correlation_after_adding_known_noise():
    """The round trip: corrupt a signal, then correct, and get the truth back."""
    rng = np.random.default_rng(0)
    n = 200_000
    shared = rng.normal(size=n)
    a_true = shared + rng.normal(size=n)  # true correlation 1/2 by construction
    b_true = shared + rng.normal(size=n)
    truth = float(np.corrcoef(a_true, b_true)[0, 1])

    noise_var = 1.0
    a_obs = a_true + rng.normal(scale=np.sqrt(noise_var), size=n)
    b_obs = b_true + rng.normal(scale=np.sqrt(noise_var), size=n)
    observed = float(np.corrcoef(a_obs, b_obs)[0, 1])

    rel_a = reliability(a_obs.var(), noise_var)
    rel_b = reliability(b_obs.var(), noise_var)
    corrected = disattenuate(observed, rel_a, rel_b)

    assert observed < truth - 0.05  # the noise really did attenuate it
    assert corrected == pytest.approx(truth, abs=0.02)


def test_works_elementwise_on_arrays():
    r = np.array([0.25, 0.25, 0.25])
    rel = np.array([1.0, 0.5, 0.01])
    out = disattenuate(r, rel, rel)
    assert out[0] == pytest.approx(0.25)
    assert out[1] == pytest.approx(0.5)
    assert np.isnan(out[2])
