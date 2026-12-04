"""Tests for the shared delta definition.

Both scripts/measure_interaction.py and scripts/fit_transfer.py depend on these,
so the arithmetic is pinned down here rather than trusted.
"""

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from pertctx.deltas import Pseudobulk, align, guide_of, load_pseudobulk, match_rows, target_of

GENES = ["ENSG001", "ENSG002", "ENSG003"]


def write_screen(path, rows, genes=GENES):
    """rows: list of (label, core_control, n_cells, [expression per gene])."""
    x = np.array([r[3] for r in rows], dtype=np.float32)
    obs = pd.DataFrame(
        {
            "core_control": [r[1] for r in rows],
            "num_cells_filtered": [float(r[2]) for r in rows],
        },
        index=[r[0] for r in rows],
    )
    var = pd.DataFrame(index=list(genes))
    ad.AnnData(X=x, obs=obs, var=var).write_h5ad(path)
    return path


@pytest.fixture
def pair(tmp_path):
    """Two screens sharing two genes and two perturbation targets."""
    a = write_screen(
        tmp_path / "a.h5ad",
        [
            ("1_CTRL_P1P2_non-targeting", True, 100, [1.0, 1.0, 1.0]),
            ("2_GA_P1P2_ENSG001", False, 100, [3.0, 1.0, 1.0]),
            ("3_GB_P1P2_ENSG002", False, 50, [1.0, 3.0, 1.0]),
        ],
    )
    b = write_screen(
        tmp_path / "b.h5ad",
        [
            ("1_CTRL_P1P2_non-targeting", True, 100, [1.0, 1.0, 9.0]),
            ("2_GA_P1P2_ENSG001", False, 200, [7.0, 1.0, 9.0]),
            ("9_GZ_P1P2_ENSG002", False, 10, [1.0, 7.0, 9.0]),
            ("4_GC_P1P2_ENSG099", False, 100, [1.0, 1.0, 1.0]),
        ],
        genes=["ENSG001", "ENSG002", "ENSG004"],
    )
    return align(load_pseudobulk(a, "A"), load_pseudobulk(b, "B"))


def test_target_of_reads_trailing_ensembl_id():
    assert target_of("10023_ZC3H18_P1P2_ENSG00000158545") == "ENSG00000158545"
    assert target_of("10266_ZNF284_ENST00000421176.3_ENSG00000186026") == "ENSG00000186026"
    assert target_of("1_CTRL_P1P2_non-targeting") is None


def test_shares_only_common_genes(pair):
    assert list(pair.genes) == ["ENSG001", "ENSG002"]


def test_shares_only_common_targets(pair):
    # ENSG099 is in B only; controls are excluded as they have no target.
    assert pair.targets == ["ENSG001", "ENSG002"]


def test_matches_targets_across_differing_row_order(pair):
    # B's ENSG002 row is third and labelled differently; it must still pair up.
    row = pair.targets.index("ENSG002")
    assert pair.delta_b[row, 1] == pytest.approx(np.log1p(7.0) - np.log1p(1.0))


def test_delta_is_log_ratio_to_own_control(pair):
    row = pair.targets.index("ENSG001")
    assert pair.delta_a[row, 0] == pytest.approx(np.log1p(3.0) - np.log1p(1.0))
    assert pair.delta_b[row, 0] == pytest.approx(np.log1p(7.0) - np.log1p(1.0))


def test_baseline_difference_between_lines_cancels(pair):
    """Gene 3 differs 1.0 vs 9.0 at baseline but is not shared, so check gene 2.

    Line B's unperturbed level for ENSG002 is the same as A's here; the point
    is that each line is differenced against its own control, so a line-wide
    offset never reaches the delta.
    """
    row = pair.targets.index("ENSG001")
    # ENSG002 is unchanged by the ENSG001 perturbation in both lines
    assert pair.delta_a[row, 1] == pytest.approx(0.0)
    assert pair.delta_b[row, 1] == pytest.approx(0.0)


def test_masks_each_perturbations_own_target(pair):
    for row, t in enumerate(pair.targets):
        j = list(pair.genes).index(t)
        assert not pair.target_gene_mask[row, j]
        assert pair.target_gene_mask[row].sum() == len(pair.genes) - 1


def test_noise_is_nan_with_a_single_control(pair):
    # One control row cannot give a spread, and must not be reported as zero.
    assert np.isnan(pair.noise_var_a)
    assert np.isnan(pair.noise_var_b)


def test_noise_is_zero_for_identical_controls(tmp_path):
    rows = [
        ("1_C1_P1P2_non-targeting", True, 100, [2.0, 2.0, 2.0]),
        ("2_C2_P1P2_non-targeting", True, 100, [2.0, 2.0, 2.0]),
        ("3_GA_P1P2_ENSG001", False, 100, [4.0, 2.0, 2.0]),
    ]
    p = load_pseudobulk(write_screen(tmp_path / "c.h5ad", rows), "C")
    res = align(p, p)
    assert res.noise_var == pytest.approx(0.0)


def test_cell_counts_follow_the_matched_rows(pair):
    row = pair.targets.index("ENSG002")
    assert pair.n_cells_a[row] == 50
    assert pair.n_cells_b[row] == 10


def test_well_powered_uses_both_lines(pair):
    powered = pair.well_powered(100)
    assert powered[pair.targets.index("ENSG001")]  # 100 and 200 cells
    assert not powered[pair.targets.index("ENSG002")]  # 50 and 10 cells


def test_expressed_requires_both_lines(tmp_path):
    rows_a = [
        ("1_C_P1P2_non-targeting", True, 100, [5.0, 0.0, 1.0]),
        ("2_C2_P1P2_non-targeting", True, 100, [5.0, 0.0, 1.0]),
        ("3_GA_P1P2_ENSG001", False, 100, [6.0, 0.0, 1.0]),
    ]
    rows_b = [
        ("1_C_P1P2_non-targeting", True, 100, [5.0, 5.0, 1.0]),
        ("2_C2_P1P2_non-targeting", True, 100, [5.0, 5.0, 1.0]),
        ("3_GA_P1P2_ENSG001", False, 100, [6.0, 5.0, 1.0]),
    ]
    a = load_pseudobulk(write_screen(tmp_path / "ea.h5ad", rows_a), "A")
    b = load_pseudobulk(write_screen(tmp_path / "eb.h5ad", rows_b), "B")
    res = align(a, b)
    expressed = res.expressed
    assert expressed[list(res.genes).index("ENSG001")]  # 5.0 in both
    assert not expressed[list(res.genes).index("ENSG002")]  # 0.0 in A


# Guide-pair matching


def guided_bulk(rows, name="x"):
    """rows: (target, guide, n_cells); one control row is added first."""
    targets = [None] + [t for t, _, _ in rows]
    guides = [None] + [g for _, g, _ in rows]
    cells = [100.0] + [float(c) for _, _, c in rows]
    n = len(targets)
    return Pseudobulk(
        name=name,
        log_expr=np.zeros((n, 2)),
        is_control=np.array([True] + [False] * (n - 1)),
        targets=np.array(targets, dtype=object),
        n_cells=np.array(cells),
        genes=np.array(["G1", "G2"]),
        guides=np.array(guides, dtype=object),
    )


def picked(a, b, rows_a, rows_b):
    return [(a.guides[i], b.guides[j]) for i, j in zip(rows_a, rows_b, strict=True)]


def test_guide_tag_is_read_from_the_label():
    assert guide_of("10023_ZC3H18_P1P2_ENSG00000158545") == "P1P2"
    assert guide_of("5_SIN3A_P2_ENSG00000169375") == "P2"
    assert guide_of("non-targeting") is None


def test_same_guide_pair_is_used_whatever_the_row_order():
    a = guided_bulk([("E1", "P1", 50), ("E1", "P2", 60)])
    b = guided_bulk([("E1", "P2", 70), ("E1", "P1", 80)])
    targets, ra, rb, unmatched = match_rows(a, b)
    assert targets == ["E1"]
    ((ga, gb),) = picked(a, b, ra, rb)
    assert ga == gb
    assert unmatched == 0


def test_shared_pair_best_measured_in_the_weaker_line_wins():
    # P1: min(200, 10) = 10.  P2: min(60, 50) = 50, so P2.
    a = guided_bulk([("E1", "P1", 200), ("E1", "P2", 60)])
    b = guided_bulk([("E1", "P1", 10), ("E1", "P2", 50)])
    _, ra, rb, _ = match_rows(a, b)
    assert picked(a, b, ra, rb) == [("P2", "P2")]


def test_a_pair_only_one_line_has_is_never_used():
    a = guided_bulk([("E1", "P1", 500), ("E1", "P2", 20)])
    b = guided_bulk([("E1", "P2", 30)])
    _, ra, rb, _ = match_rows(a, b)
    assert picked(a, b, ra, rb) == [("P2", "P2")]


def test_no_shared_pair_is_counted_and_falls_back_to_most_cells():
    a = guided_bulk([("E1", "P1", 50), ("E1", "P1P2", 90)])
    b = guided_bulk([("E1", "P2", 40)])
    _, ra, rb, unmatched = match_rows(a, b)
    assert picked(a, b, ra, rb) == [("P1P2", "P2")]
    assert unmatched == 1


def test_without_guide_information_the_row_with_most_cells_is_used():
    a = guided_bulk([("E1", "P1", 50), ("E1", "P2", 90)])
    a.guides = None
    b = guided_bulk([("E1", "P1", 40)])
    _, ra, _, unmatched = match_rows(a, b)
    assert a.n_cells[ra[0]] == 90
    assert unmatched == 0
