"""Tests for the scoring code.

These exist because a duplicate copy of this scoring produced a published
error: one line used .mean() where it needed nanmean(), so every row that
contained a masked entry -- which is every row, since each perturbation's own
target gene is excluded -- came out NaN, and the fraction of positive
correlations was reported as 0.40 when the truth was 0.88. The first test
below is that bug.
"""

import numpy as np
import pytest

from pertctx.metrics import (
    format_row,
    per_row_correlation,
    score,
    variance_explained,
)


def test_one_masked_entry_does_not_destroy_the_row():
    """The published-error regression: a NaN must be skipped, not propagated."""
    truth = np.array([[1.0, 2.0, 3.0, 4.0]])
    pred = truth.copy()
    pred[0, 1] = np.nan
    truth_masked = truth.copy()
    truth_masked[0, 1] = np.nan

    r = per_row_correlation(pred, truth_masked)
    assert np.isfinite(r[0])
    assert r[0] == pytest.approx(1.0)

    s = score(pred, truth_masked)
    assert s["frac_positive"] == pytest.approx(1.0)
    assert s["r_median"] == pytest.approx(1.0)


def test_perfect_and_flipped_predictions():
    truth = np.array([[1.0, -2.0, 3.0], [0.5, 0.25, -1.0]])
    assert per_row_correlation(truth, truth) == pytest.approx([1.0, 1.0])
    assert per_row_correlation(-truth, truth) == pytest.approx([-1.0, -1.0])
    assert score(-truth, truth)["frac_positive"] == pytest.approx(0.0)


def test_constant_prediction_has_no_correlation():
    """A flat prediction must score NaN, not a flattering zero."""
    truth = np.array([[1.0, -2.0, 3.0], [0.5, 0.25, -1.0]])
    s = score(np.zeros_like(truth), truth)
    assert np.isnan(s["r_overall"])
    assert np.isnan(s["r_median"])
    assert np.isnan(s["frac_positive"])
    assert s["mse"] == pytest.approx(np.mean(truth**2))


def test_median_and_fraction_use_only_defined_rows():
    """A row with no correlation is left out rather than counted as a failure."""
    truth = np.array([[1.0, 2.0, 3.0], [1.0, 2.0, 3.0]])
    pred = np.array([[1.0, 2.0, 3.0], [7.0, 7.0, 7.0]])
    s = score(pred, truth)
    assert s["frac_positive"] == pytest.approx(1.0)
    assert s["r_median"] == pytest.approx(1.0)


def test_all_rows_undefined_gives_nan_not_an_error():
    truth = np.array([[1.0, 2.0], [3.0, 4.0]])
    s = score(np.full_like(truth, 5.0), truth)
    assert np.isnan(s["r_median"])
    assert np.isnan(s["frac_positive"])


def test_variance_explained_anchors():
    truth = np.array([[1.0, -2.0], [3.0, 0.5]])
    assert variance_explained(np.zeros_like(truth), truth) == pytest.approx(0.0)
    assert variance_explained(truth, truth) == pytest.approx(1.0)
    # Twice the truth leaves exactly as much squared error as predicting zero.
    assert variance_explained(2 * truth, truth) == pytest.approx(0.0)
    assert variance_explained(3 * truth, truth) < 0


def test_variance_explained_ignores_masked_entries():
    truth = np.array([[1.0, np.nan, 3.0]])
    pred = np.array([[1.0, 99.0, 3.0]])
    assert variance_explained(pred, truth) == pytest.approx(1.0)


def test_format_row_is_one_line_and_names_the_model():
    truth = np.array([[1.0, -2.0, 3.0]])
    line = format_row("model_x", truth, truth)
    assert "\n" not in line
    assert line.startswith("model_x")
    assert "100.0%" in line
