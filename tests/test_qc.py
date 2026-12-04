"""Tests for the knockdown check, on a hand-built screen."""

import numpy as np
import pytest

from pertctx.deltas import Pseudobulk
from pertctx.qc import clean, knockdown_passes, remaining_fraction


def screen():
    # genes G1, G2, G3; control mean counts 10, 4, 0
    counts = np.array(
        [
            [10, 4, 0],  # control
            [10, 4, 0],  # control
            [2, 4, 0],  # G1 knocked down to 20%
            [7, 4, 0],  # G1 at 70%: failed
            [10, 1, 0],  # G2 at 25%
            [10, 4, 0],  # G3: no control expression to compare
            [10, 4, 0],  # G9: target not measured
        ],
        dtype=float,
    )
    return Pseudobulk(
        name="s",
        log_expr=np.log1p(counts),
        is_control=np.array([True, True, False, False, False, False, False]),
        targets=np.array([None, None, "G1", "G1", "G2", "G3", "G9"], dtype=object),
        n_cells=np.array([100, 100, 50, 60, 10, 80, 90], dtype=float),
        genes=np.array(["G1", "G2", "G3"]),
        guides=np.array([None, None, "P1", "P2", "P1", "P1", "P1"], dtype=object),
    )


def test_remaining_fraction_is_target_over_control():
    rem = remaining_fraction(screen())
    assert rem[2] == pytest.approx(0.2)
    assert rem[3] == pytest.approx(0.7)
    assert rem[4] == pytest.approx(0.25)


def test_unmeasurable_rows_are_nan():
    rem = remaining_fraction(screen())
    assert np.isnan(rem[[0, 1, 5, 6]]).all()


def test_only_failed_knockdowns_are_dropped():
    assert list(knockdown_passes(screen())) == [True, True, True, False, True, True, True]


def test_clean_keeps_controls_and_the_other_guide_pair():
    s = clean(screen())
    assert int(s.is_control.sum()) == 2
    assert list(s.guides[~s.is_control]) == ["P1", "P1", "P1", "P1"]
    assert "P2" not in list(s.guides)


def test_min_cells_never_drops_controls():
    s = clean(screen(), knockdown=False, min_cells=55)
    assert int(s.is_control.sum()) == 2
    assert sorted(s.n_cells[~s.is_control]) == [60, 80, 90]
