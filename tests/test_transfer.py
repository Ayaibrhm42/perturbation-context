"""Tests for the transfer models.

Each model is given data it should fit exactly, so the test says what the
model is supposed to recover rather than only that it runs. The expression
features are checked for rank, because an earlier version of them was rank
deficient and its fitted weights were therefore meaningless.
"""

import numpy as np
import pytest

from pertctx.transfer import (
    EssentialityAffine,
    FeatureAffine,
    FeatureScale,
    GlobalScale,
    PerGeneAffine,
    PerGeneScale,
    expression_features,
    oracle_knobs,
)

N_PERT, N_GENE = 40, 6


def synthetic(scales, offsets=None, seed=0):
    """A target line whose response is a known per-gene transform of the source."""
    rng = np.random.default_rng(seed)
    d_src = rng.normal(size=(N_PERT, N_GENE))
    d_tgt = scales * d_src
    if offsets is not None:
        d_tgt = d_tgt + offsets
    weights = np.ones_like(d_src)
    return {"d_src": d_src, "d_tgt": d_tgt, "weights": weights}


def test_global_scale_recovers_a_single_factor():
    data = synthetic(np.full(N_GENE, 0.37))
    model = GlobalScale().fit(**data)
    assert model.scale == pytest.approx(0.37)
    assert model.predict(data["d_src"]) == pytest.approx(data["d_tgt"])


def test_global_scale_is_zero_when_the_source_is_silent():
    data = synthetic(np.ones(N_GENE))
    data["d_src"] = np.zeros_like(data["d_src"])
    assert GlobalScale().fit(**data).scale == 0.0


def test_per_gene_scale_unshrunk_recovers_every_gene():
    true = np.linspace(0.1, 1.5, N_GENE)
    data = synthetic(true)
    model = PerGeneScale(shrink=0.0).fit(**data)
    assert model.scales == pytest.approx(true)


def test_per_gene_scale_collapses_to_global_under_heavy_shrinkage():
    true = np.linspace(0.1, 1.5, N_GENE)
    data = synthetic(true)
    model = PerGeneScale(shrink=1e9).fit(**data)
    assert model.scales == pytest.approx(np.full(N_GENE, model.global_scale), abs=1e-5)


def test_shrinkage_pulls_towards_the_global_scale_monotonically():
    true = np.linspace(0.1, 1.5, N_GENE)
    data = synthetic(true)
    light = PerGeneScale(shrink=0.1).fit(**data)
    heavy = PerGeneScale(shrink=10.0).fit(**data)
    spread_light = light.scales.std()
    spread_heavy = heavy.scales.std()
    assert spread_heavy < spread_light


def test_per_gene_affine_recovers_scale_and_offset():
    true_scales = np.linspace(0.2, 1.1, N_GENE)
    true_offsets = np.linspace(-0.5, 0.5, N_GENE)
    data = synthetic(true_scales, offsets=true_offsets)
    model = PerGeneAffine(shrink=0.0).fit(**data)
    assert model.scales == pytest.approx(true_scales)
    assert model.offsets == pytest.approx(true_offsets)
    assert model.predict(data["d_src"]) == pytest.approx(data["d_tgt"])


def test_affine_fits_a_pure_offset_that_a_scale_alone_cannot():
    """This is why target_mean is a strong baseline and M1 alone is not."""
    data = synthetic(np.zeros(N_GENE), offsets=np.full(N_GENE, 0.8))
    affine = PerGeneAffine(shrink=0.0).fit(**data)
    assert affine.offsets == pytest.approx(np.full(N_GENE, 0.8))
    assert affine.predict(data["d_src"]) == pytest.approx(data["d_tgt"])

    scale_only = PerGeneScale(shrink=0.0).fit(**data)
    assert not np.allclose(scale_only.predict(data["d_src"]), data["d_tgt"])


def test_zero_weight_rows_are_excluded_from_the_fit():
    """A masked perturbation must not influence the fitted scales at all."""
    data = synthetic(np.full(N_GENE, 0.5))
    polluted = {k: v.copy() for k, v in data.items()}
    polluted["d_tgt"][0] = 1e6
    polluted["weights"][0] = 0.0
    clean = GlobalScale().fit(
        d_src=data["d_src"][1:], d_tgt=data["d_tgt"][1:], weights=data["weights"][1:]
    )
    assert GlobalScale().fit(**polluted).scale == pytest.approx(clean.scale)


def test_expression_features_are_full_rank():
    """An earlier feature set included min(src, tgt), which is redundant:
    src + tgt = |src - tgt| + 2 min(src, tgt) exactly. That left the design
    matrix rank 4 of 5, so the fitted weights were not identified."""
    rng = np.random.default_rng(1)
    phi = expression_features(rng.gamma(2, 1, 200), rng.gamma(2, 1, 200))
    assert np.linalg.matrix_rank(phi) == phi.shape[1]


def test_expression_features_standardise_all_but_the_intercept():
    rng = np.random.default_rng(2)
    phi = expression_features(rng.gamma(2, 1, 200), rng.gamma(2, 1, 200))
    assert phi[:, 0] == pytest.approx(1.0)
    assert phi[:, 1:].mean(axis=0) == pytest.approx(0.0, abs=1e-12)
    assert phi[:, 1:].std(axis=0) == pytest.approx(1.0)


def test_feature_scale_recovers_the_weights_it_was_built_from():
    """With the scale genuinely linear in the features and a vanishing ridge,
    the normal equations must return the weights used to generate the data."""
    rng = np.random.default_rng(3)
    phi = expression_features(rng.gamma(2, 1, N_GENE), rng.gamma(2, 1, N_GENE))
    true_w = np.array([0.4, 0.2, -0.1, 0.05])
    data = synthetic(phi @ true_w)
    model = FeatureScale(ridge=1e-12).fit(phi=phi, **data)
    assert model.weights_ == pytest.approx(true_w, abs=1e-6)
    assert model.predict(data["d_src"]) == pytest.approx(data["d_tgt"])


def test_feature_scale_matches_global_when_only_the_intercept_is_needed():
    rng = np.random.default_rng(4)
    phi = expression_features(rng.gamma(2, 1, N_GENE), rng.gamma(2, 1, N_GENE))
    data = synthetic(np.full(N_GENE, 0.62))
    model = FeatureScale(ridge=1e-12).fit(phi=phi, **data)
    assert model.scales == pytest.approx(np.full(N_GENE, 0.62), abs=1e-6)


def test_feature_affine_recovers_both_sets_of_weights():
    """With scale and offset genuinely linear in the features, the 2K system
    must return the weights the data was generated from."""
    rng = np.random.default_rng(5)
    phi = expression_features(rng.gamma(2, 1, N_GENE), rng.gamma(2, 1, N_GENE))
    w_true = np.array([0.4, 0.2, -0.1, 0.05])
    u_true = np.array([-0.3, 0.15, 0.08, -0.02])
    data = synthetic(phi @ w_true, offsets=phi @ u_true)
    model = FeatureAffine(ridge=1e-12).fit(phi=phi, **data)
    k = phi.shape[1]
    assert model.weights_[:k] == pytest.approx(w_true, abs=1e-6)
    assert model.weights_[k:] == pytest.approx(u_true, abs=1e-6)
    assert model.predict(data["d_src"]) == pytest.approx(data["d_tgt"])


def test_feature_affine_fits_a_pure_offset_that_feature_scale_cannot():
    """The gap this model exists to close: FeatureScale has no offset term."""
    rng = np.random.default_rng(6)
    phi = expression_features(rng.gamma(2, 1, N_GENE), rng.gamma(2, 1, N_GENE))
    u_true = np.array([-0.4, 0.1, 0.0, 0.0])
    data = synthetic(np.zeros(N_GENE), offsets=phi @ u_true)

    affine = FeatureAffine(ridge=1e-12).fit(phi=phi, **data)
    assert affine.predict(data["d_src"]) == pytest.approx(data["d_tgt"], abs=1e-6)

    scale_only = FeatureScale(ridge=1e-12).fit(phi=phi, **data)
    assert not np.allclose(scale_only.predict(data["d_src"]), data["d_tgt"])


def knob_data(gamma, beta, n_pert=400, n_gene=30, seed=1):
    """Data built exactly from the EssentialityAffine model, features already standard."""
    rng = np.random.default_rng(seed)
    f = rng.normal(size=(n_pert, len(gamma)))
    f = (f - f.mean(0)) / f.std(0)
    scales = rng.uniform(0.3, 1.5, size=n_gene)
    offsets = rng.normal(scale=0.5, size=n_gene)
    d_src = rng.normal(size=(n_pert, n_gene))
    a, b = 1 + f @ gamma, 1 + f @ beta
    d_tgt = a[:, None] * offsets + b[:, None] * scales * d_src
    return {"d_src": d_src, "d_tgt": d_tgt, "weights": np.ones_like(d_src), "pfeat": f}


def test_essentiality_affine_recovers_the_knobs_it_was_built_from():
    gamma, beta = np.array([0.3, -0.1]), np.array([-0.2, 0.15])
    data = knob_data(gamma, beta)
    model = EssentialityAffine(shrink=0.0, ridge=0.0, n_iter=50).fit(**data)
    assert model.gamma == pytest.approx(gamma, abs=1e-3)
    assert model.beta == pytest.approx(beta, abs=1e-3)
    pred = model.predict(data["d_src"], pfeat=data["pfeat"])
    assert pred == pytest.approx(data["d_tgt"], abs=1e-3)


def test_essentiality_affine_without_information_is_per_gene_affine():
    """A constant feature carries nothing, so the knobs must stay at 1."""
    data = synthetic(np.linspace(0.5, 2.0, N_GENE), offsets=np.linspace(-1, 1, N_GENE))
    pfeat = np.full((N_PERT, 1), 3.0)
    knob = EssentialityAffine(shrink=1.0).fit(**data, pfeat=pfeat)
    plain = PerGeneAffine(shrink=1.0).fit(**data)
    assert knob.scales == pytest.approx(plain.scales)
    assert knob.offsets == pytest.approx(plain.offsets)


def test_missing_feature_gives_a_neutral_knob():
    data = knob_data(np.array([0.3]), np.array([-0.2]))
    model = EssentialityAffine(shrink=0.0, ridge=0.0, n_iter=50).fit(**data)
    x = np.ones((1, data["d_src"].shape[1]))
    got = model.predict(x, pfeat=np.array([[np.nan]]))
    assert got[0] == pytest.approx(model.offsets + model.scales)


def test_new_perturbations_are_standardised_with_fit_set_statistics():
    data = knob_data(np.array([0.3]), np.array([-0.2]))
    data["pfeat"] = data["pfeat"] * 2.0 + 5.0  # same information, other units
    model = EssentialityAffine(shrink=0.0, ridge=0.0, n_iter=50).fit(**data)
    x = data["d_src"][:3]
    one = model.predict(x, pfeat=data["pfeat"][:3])
    assert one == pytest.approx(data["d_tgt"][:3], abs=1e-3)


def test_oracle_recovers_each_perturbations_own_knobs():
    data = knob_data(np.array([0.3]), np.array([-0.2]))
    rng = np.random.default_rng(0)
    offsets, scales = rng.normal(size=30), rng.uniform(0.3, 1.5, size=30)
    a, b = rng.uniform(0.5, 1.5, 400), rng.uniform(0.5, 1.5, 400)
    d_tgt = a[:, None] * offsets + b[:, None] * scales * data["d_src"]
    mask = np.ones_like(d_tgt, dtype=bool)
    pred, knobs = oracle_knobs(offsets, scales, data["d_src"], d_tgt, mask)
    assert knobs[:, 0] == pytest.approx(a)
    assert knobs[:, 1] == pytest.approx(b)
    assert pred == pytest.approx(d_tgt)


def test_oracle_is_never_worse_than_neutral_knobs():
    """a = b = 1 is one of the choices the oracle has, so it can only do better."""
    rng = np.random.default_rng(3)
    d_src, d_tgt = rng.normal(size=(50, 20)), rng.normal(size=(50, 20))
    offsets, scales = rng.normal(size=20), rng.uniform(0.2, 1.0, size=20)
    mask = rng.random((50, 20)) > 0.1
    pred, _ = oracle_knobs(offsets, scales, d_src, d_tgt, mask)
    neutral = offsets + scales * d_src
    err = lambda q: np.where(mask, (q - d_tgt) ** 2, 0).sum(axis=1)  # noqa: E731
    assert (err(pred) <= err(neutral) + 1e-9).all()
