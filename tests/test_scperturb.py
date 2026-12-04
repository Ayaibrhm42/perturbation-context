"""Tests for pseudobulking a scPerturb single-cell screen.

The arithmetic is pinned against means computed by hand, because every
downstream number depends on this step producing the same kind of profile
Replogle published. The chunked read is exercised with more cells than one
chunk so the accumulation is actually tested, not just the single-chunk path.
"""

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from pertctx import scperturb
from pertctx.deltas import align
from pertctx.scperturb import (
    pseudobulk_scperturb,
    symbol_to_ensembl,
)

GENES = ["ENSG001", "ENSG002", "ENSG003"]
SYMBOLS = ["AAA", "BBB", "CCC"]


def write_cells(path, rows, genes=GENES, extra=None, sparse=False):
    """rows: list of (perturbation, [counts per gene]); extra: dict of obs columns."""
    x = np.array([r[1] for r in rows], dtype=np.float32)
    obs = pd.DataFrame({"perturbation": [r[0] for r in rows]})
    obs.index = [f"cell{i}" for i in range(len(rows))]
    for k, v in (extra or {}).items():
        obs[k] = v
    var = pd.DataFrame({"gene_name": SYMBOLS[: len(genes)]}, index=list(genes))
    ad.AnnData(X=sp.csr_matrix(x) if sparse else x, obs=obs, var=var).write_h5ad(path)
    return path


def write_symbol_source(path):
    var = pd.DataFrame({"gene_name": SYMBOLS}, index=GENES)
    ad.AnnData(
        X=np.zeros((1, 3), dtype=np.float32),
        obs=pd.DataFrame(index=["x"]),
        var=var,
    ).write_h5ad(path)
    return path


def test_profile_is_the_mean_count_per_cell(tmp_path):
    p = write_cells(
        tmp_path / "s.h5ad",
        [
            ("AAA", [10, 0, 2]),
            ("AAA", [20, 4, 0]),
            ("control", [1, 1, 1]),
            ("control", [3, 3, 3]),
        ],
    )
    bulk, rep = pseudobulk_scperturb(p, "S", symbol_map={"AAA": "ENSG001"})
    row = list(bulk.targets).index("ENSG001")
    assert bulk.log_expr[row] == pytest.approx(np.log1p([15.0, 2.0, 1.0]))
    assert bulk.n_cells[row] == 2
    assert rep.n_cells_used == 4


def test_each_control_guide_becomes_its_own_profile(tmp_path):
    p = write_cells(
        tmp_path / "s.h5ad",
        [("control", [1, 1, 1])] * 4 + [("AAA", [5, 5, 5])],
        extra={"guide_id": ["g1", "g1", "g2", "g2", "gA"]},
    )
    bulk, rep = pseudobulk_scperturb(p, "S", symbol_map={"AAA": "ENSG001"})
    assert rep.n_control_profiles == 2
    assert "guide_id" in rep.control_grouping
    assert int(bulk.is_control.sum()) == 2


def test_controls_grouped_by_guide_are_still_marked_as_controls(tmp_path):
    """Guide ids look nothing like the word "control", so the mask must not be
    inferred from the profile name."""
    p = write_cells(
        tmp_path / "s.h5ad",
        [("control", [1, 1, 1])] * 4 + [("AAA", [5, 5, 5])],
        extra={"guide_id": ["NTC_0012", "NTC_0012", "NTC_0044", "NTC_0044", "sgAAA"]},
    )
    bulk, _ = pseudobulk_scperturb(p, "S", symbol_map={"AAA": "ENSG001"})
    names = {n for n, c in zip(bulk.targets, bulk.is_control, strict=True) if c}
    assert int(bulk.is_control.sum()) == 2
    assert names == {None}


def test_controls_split_into_groups_when_no_guide_column(tmp_path):
    p = write_cells(
        tmp_path / "s.h5ad",
        [("control", [1, 1, 1])] * 40 + [("AAA", [5, 5, 5])],
    )
    bulk, rep = pseudobulk_scperturb(p, "S", symbol_map={"AAA": "ENSG001"}, group_cells=10)
    assert rep.n_control_profiles >= 2
    assert "random groups" in rep.control_grouping
    assert int(bulk.is_control.sum()) == rep.n_control_profiles


def test_combination_perturbations_are_dropped(tmp_path):
    p = write_cells(
        tmp_path / "s.h5ad",
        [("AAA", [1, 1, 1]), ("AAA_BBB", [9, 9, 9]), ("control", [0, 0, 0])],
        extra={"nperts": [1, 2, 0]},
    )
    bulk, rep = pseudobulk_scperturb(p, "S", symbol_map={"AAA": "ENSG001"})
    assert rep.dropped_multi_perturbation == 1
    assert rep.n_cells_used == 2
    assert "AAA_BBB" not in [str(t) for t in bulk.targets]


def test_unmapped_symbols_are_counted_and_get_no_target(tmp_path):
    p = write_cells(
        tmp_path / "s.h5ad",
        [("AAA", [1, 1, 1]), ("ZZZ", [2, 2, 2]), ("control", [0, 0, 0])],
    )
    bulk, rep = pseudobulk_scperturb(p, "S", symbol_map={"AAA": "ENSG001"})
    assert rep.n_perturbations_mapped == 1
    assert rep.n_perturbations_unmapped == 1
    assert sum(1 for t in bulk.targets if t is None) == 2  # control + unmapped


def test_chunked_accumulation_matches_a_single_pass(tmp_path, monkeypatch):
    rng = np.random.default_rng(0)
    rows = []
    for i in range(300):
        rows.append(("AAA" if i % 3 else "control", rng.integers(0, 30, 3).tolist()))
    p = write_cells(tmp_path / "s.h5ad", rows, sparse=True)

    monkeypatch.setattr(scperturb, "CHUNK", 10_000)
    whole, _ = pseudobulk_scperturb(p, "S", symbol_map={"AAA": "ENSG001"})
    monkeypatch.setattr(scperturb, "CHUNK", 7)
    chunked, _ = pseudobulk_scperturb(p, "S", symbol_map={"AAA": "ENSG001"})

    assert chunked.log_expr == pytest.approx(whole.log_expr)
    assert chunked.n_cells == pytest.approx(whole.n_cells)


def test_sparse_and_dense_inputs_agree(tmp_path):
    rows = [("AAA", [4, 0, 6]), ("AAA", [2, 2, 0]), ("control", [1, 0, 1])]
    dense, _ = pseudobulk_scperturb(
        write_cells(tmp_path / "d.h5ad", rows), "D", symbol_map={"AAA": "ENSG001"}
    )
    spars, _ = pseudobulk_scperturb(
        write_cells(tmp_path / "s.h5ad", rows, sparse=True),
        "S",
        symbol_map={"AAA": "ENSG001"},
    )
    assert dense.log_expr == pytest.approx(spars.log_expr)


def test_symbol_map_comes_from_the_files_own_var(tmp_path):
    smap = symbol_to_ensembl(write_symbol_source(tmp_path / "v.h5ad"))
    assert smap == {"AAA": "ENSG001", "BBB": "ENSG002", "CCC": "ENSG003"}


def test_missing_perturbation_column_is_an_error(tmp_path):
    x = np.zeros((2, 3), dtype=np.float32)
    obs = pd.DataFrame({"something_else": ["a", "b"]}, index=["c0", "c1"])
    var = pd.DataFrame({"gene_name": SYMBOLS}, index=GENES)
    p = tmp_path / "bad.h5ad"
    ad.AnnData(X=x, obs=obs, var=var).write_h5ad(p)
    with pytest.raises(ValueError, match="perturbation"):
        pseudobulk_scperturb(p)


def test_result_aligns_with_a_replogle_style_screen(tmp_path):
    """The point of the module: the output must drop into `align` unchanged."""
    sc = write_cells(
        tmp_path / "sc.h5ad",
        [("AAA", [10, 2, 2]), ("BBB", [2, 10, 2])]
        + [("control", [2, 2, 2]), ("control", [4, 4, 4])],
        extra={"guide_id": ["sgA", "sgB", "g1", "g2"]},
    )
    bulk, _ = pseudobulk_scperturb(sc, "SC", symbol_map={"AAA": "ENSG001", "BBB": "ENSG002"})

    # A Replogle-style pseudobulk screen over the same gene ids.
    x = np.array([[8, 3, 3], [3, 8, 3], [3, 3, 3], [5, 5, 5]], dtype=np.float32)
    obs = pd.DataFrame(
        {"core_control": [False, False, True, True], "num_cells_filtered": [80.0] * 4},
        index=[
            "1_AAA_P1_ENSG001",
            "2_BBB_P1_ENSG002",
            "3_non-targeting_non-targeting_non-targeting",
            "4_non-targeting_non-targeting_non-targeting",
        ],
    )
    rep_path = tmp_path / "rep.h5ad"
    ad.AnnData(X=x, obs=obs, var=pd.DataFrame(index=GENES)).write_h5ad(rep_path)
    from pertctx.deltas import load_pseudobulk

    al = align(bulk, load_pseudobulk(rep_path, "REP"))
    assert al.targets == ["ENSG001", "ENSG002"]
    assert al.delta_a.shape == (2, 3)
    # Each perturbation's own target gene is masked on both sides.
    assert not al.target_gene_mask[0, list(al.genes).index("ENSG001")]
    assert not al.target_gene_mask[1, list(al.genes).index("ENSG002")]


# Replogle-format labels: one profile per guide pair, ids read from the label.


def labelled_cells(path):
    rows = [
        ("AAA", "1_AAA_P1_ENSG001", [10, 0, 0]),
        ("AAA", "1_AAA_P1_ENSG001", [20, 0, 0]),
        ("AAA", "2_AAA_P2_ENSG001", [0, 9, 0]),
        ("FUSED", "3_FUSED_P1P2_nan", [1, 1, 1]),
        ("control", "non-targeting", [2, 2, 2]),
        ("control", "non-targeting", [4, 4, 4]),
    ]
    return write_cells(
        path,
        [(r[0], r[2]) for r in rows],
        extra={
            "gene_transcript": [r[1] for r in rows],
            "guide_id": ["a1", "a1", "a2", "f", "g1", "g2"],
        },
    )


def test_label_column_keeps_each_guide_pair_separate(tmp_path):
    bulk, _ = pseudobulk_scperturb(
        labelled_cells(tmp_path / "s.h5ad"), label_column="gene_transcript"
    )
    rows = {g: i for i, (t, g) in enumerate(zip(bulk.targets, bulk.guides, strict=True)) if t}
    assert set(rows) == {"P1", "P2"}
    assert bulk.log_expr[rows["P1"]] == pytest.approx(np.log1p([15.0, 0.0, 0.0]))
    assert bulk.log_expr[rows["P2"]] == pytest.approx(np.log1p([0.0, 9.0, 0.0]))
    assert bulk.n_cells[rows["P1"]] == 2


def test_label_without_an_ensembl_id_gets_no_target(tmp_path):
    bulk, rep = pseudobulk_scperturb(
        labelled_cells(tmp_path / "s.h5ad"), label_column="gene_transcript"
    )
    assert rep.n_perturbations_mapped == 2
    assert rep.n_perturbations_unmapped == 1
    assert int(bulk.is_control.sum()) == 2


def test_gene_ids_can_come_from_a_var_column(tmp_path):
    p = tmp_path / "s.h5ad"
    x = np.ones((2, 2), dtype=np.float32)
    obs = pd.DataFrame({"perturbation": ["AAA", "control"]}, index=["c0", "c1"])
    var = pd.DataFrame({"ensembl_id": ["ENSG001", "ENSG002"]}, index=["AAA", "BBB"])
    ad.AnnData(X=x, obs=obs, var=var).write_h5ad(p)
    bulk, _ = pseudobulk_scperturb(p, gene_column="ensembl_id")
    assert list(bulk.genes) == ["ENSG001", "ENSG002"]


def test_duplicated_gene_ids_are_refused(tmp_path):
    p = tmp_path / "s.h5ad"
    x = np.ones((2, 2), dtype=np.float32)
    obs = pd.DataFrame({"perturbation": ["AAA", "control"]}, index=["c0", "c1"])
    var = pd.DataFrame({"ensembl_id": ["ENSG001", "ENSG001"]}, index=["AAA", "BBB"])
    ad.AnnData(X=x, obs=obs, var=var).write_h5ad(p)
    with pytest.raises(ValueError, match="duplicated"):
        pseudobulk_scperturb(p, gene_column="ensembl_id")


def test_labelled_screen_matches_guide_pairs_with_replogle(tmp_path):
    """With guides known on both sides, align compares the same pair."""
    sc, _ = pseudobulk_scperturb(
        labelled_cells(tmp_path / "s.h5ad"), label_column="gene_transcript"
    )
    x = np.array([[5, 5, 5], [6, 6, 6], [3, 3, 3], [3, 3, 3]], dtype=np.float32)
    obs = pd.DataFrame(
        {
            "core_control": [False, False, True, True],
            "num_cells_filtered": [10.0, 500.0, 80.0, 80.0],
        },
        index=["1_AAA_P1_ENSG001", "9_AAA_P3_ENSG001", "c_x_y_z", "d_x_y_z"],
    )
    rep_path = tmp_path / "rep.h5ad"
    ad.AnnData(X=x, obs=obs, var=pd.DataFrame(index=GENES)).write_h5ad(rep_path)
    from pertctx.deltas import load_pseudobulk

    al = align(sc, load_pseudobulk(rep_path, "REP"))
    assert al.targets == ["ENSG001"]
    assert al.n_cells_b[0] == 10.0  # the shared P1 row, not the bigger P3 one
