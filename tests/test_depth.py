"""Tests for the common depth scale (rule 8 of docs/qc-rules.md)."""

import numpy as np
import pandas as pd
import pytest
from test_deltas import write_screen

from pertctx import depth
from pertctx.deltas import load_pseudobulk


def screens(tmp_path):
    k = write_screen(
        tmp_path / "k.h5ad",
        [("c", True, 10, [2.0, 2.0, 5.0]), ("p_X_P1_ENSG001", False, 10, [1.0, 2.0, 5.0])],
        genes=["ENSG001", "ENSG002", "ENSG003"],
    )
    d = write_screen(  # twice as deep; ENSG003 not measured, ENSG004 extra
        tmp_path / "d.h5ad",
        [("c", True, 10, [4.0, 4.0, 9.0]), ("p_X_P1_ENSG001", False, 10, [2.0, 4.0, 9.0])],
        genes=["ENSG001.5", "ENSG002", "ENSG004"],
    )
    return {"K562": k, "Deep": d}


def test_factor_matches_control_totals_over_shared_genes(tmp_path):
    t = depth.compute_factors(screens(tmp_path)).set_index("line")
    assert t.loc["K562", "shared_genes"] == 2  # version suffix stripped
    assert t.loc["K562", "factor"] == 1.0
    assert t.loc["Deep", "factor"] == pytest.approx(4.0 / 8.0)


def test_load_applies_factor_and_raw_switches_it_off(tmp_path, monkeypatch):
    paths = screens(tmp_path)
    table = tmp_path / "processed" / "depth_factors.csv"
    table.parent.mkdir()
    depth.compute_factors(paths).to_csv(table, index=False)
    cfg = type("C", (), {"paths": type("P", (), {"data_dir": tmp_path})()})()
    monkeypatch.setattr(depth, "load_config", lambda: cfg)

    monkeypatch.setenv("PERTCTX_RULER", "common")
    deep = load_pseudobulk(paths["Deep"], "Deep")
    k562 = load_pseudobulk(paths["K562"], "K562")
    # After scaling the deeper screen reads like K562, so the deltas agree.
    np.testing.assert_allclose(np.expm1(deep.log_expr[:, :2]), np.expm1(k562.log_expr[:, :2]))

    monkeypatch.setenv("PERTCTX_RULER", "raw")
    raw = load_pseudobulk(paths["Deep"], "Deep")
    np.testing.assert_allclose(np.expm1(raw.log_expr[0]), [4.0, 4.0, 9.0], rtol=1e-6)


def test_unknown_file_or_mode_is_refused(tmp_path, monkeypatch):
    monkeypatch.setenv("PERTCTX_RULER", "other")
    with pytest.raises(ValueError):
        depth.factor_for(tmp_path / "x.h5ad")
    monkeypatch.setenv("PERTCTX_RULER", "common")
    (tmp_path / "processed").mkdir()
    pd.DataFrame({"file": ["y.h5ad"], "factor": [1.0]}).to_csv(
        tmp_path / "processed" / "depth_factors.csv", index=False
    )
    cfg = type("C", (), {"paths": type("P", (), {"data_dir": tmp_path})()})()
    monkeypatch.setattr(depth, "load_config", lambda: cfg)
    with pytest.raises(RuntimeError):
        depth.factor_for(tmp_path / "x.h5ad")
