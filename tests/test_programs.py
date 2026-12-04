"""Tests for the gene-program statistic behind Predictions 3 and 3b."""

import json

import numpy as np
from scipy.stats import spearmanr

from pertctx.programs import (
    _spearman,
    load_gene_set,
    own_target_masked,
    program_s,
    symbol_to_ensembl,
)


def test_spearman_matches_scipy():
    rng = np.random.default_rng(0)
    x, y = rng.normal(size=(50, 3)), rng.normal(size=50)
    from scipy.stats import rankdata

    got = _spearman(x, rankdata(y))
    want = [spearmanr(x[:, j], y)[0] for j in range(3)]
    assert np.allclose(got, want)


def test_own_target_is_blanked():
    d = own_target_masked(np.ones((2, 3)), ["g2", "x"], ["g1", "g2", "g3"])
    assert np.isnan(d[0, 1]) and np.isfinite(d).sum() == 5


def test_program_tracking_essentiality_gives_positive_s():
    rng = np.random.default_rng(1)
    n, g = 300, 400
    chronos = rng.normal(size=n)
    delta = rng.normal(size=(n, g))
    delta[:, :20] += -0.5 * chronos[:, None]  # program genes rise as chronos falls
    out = program_s(delta, chronos, np.arange(20), np.arange(g), rng, n_random=200)
    assert out["rho"] < -0.5
    assert out["S"] > 0.5
    assert out["n"] == n and out["k"] == 20


def test_program_like_random_genes_gives_s_near_zero():
    rng = np.random.default_rng(2)
    n, g = 300, 400
    chronos = rng.normal(size=n)
    delta = rng.normal(size=(n, g)) - 0.2 * chronos[:, None]  # every gene the same
    out = program_s(delta, chronos, np.arange(20), np.arange(g), rng, n_random=200)
    assert abs(out["S"]) < 0.1


def test_missing_chronos_rows_are_dropped():
    rng = np.random.default_rng(3)
    chronos = rng.normal(size=40)
    chronos[:5] = np.nan
    out = program_s(rng.normal(size=(40, 30)), chronos, [0, 1], np.arange(30), rng, 10)
    assert out["n"] == 35


def test_gene_set_and_symbol_mapping(tmp_path):
    p = tmp_path / "s.json"
    p.write_text(json.dumps({"SET": {"geneSymbols": ["A", "OLD"]}}))
    assert load_gene_set(p) == ("SET", ["A", "OLD"])
    g = tmp_path / "Gene.csv"
    g.write_text("symbol,prev_symbol,ensembl_gene_id\nA,,EA\nB,OLD,EB\nC,A|AMB,EC\nD,AMB,ED\n")
    m = symbol_to_ensembl(g)
    assert m["A"] == "EA"  # approved symbol wins over C's previous symbol
    assert m["OLD"] == "EB"
    assert "AMB" not in m  # previous symbol of two genes: ambiguous
