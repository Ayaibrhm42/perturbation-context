"""Fit and score cross-cell-line transfer models against the baselines.

Perturbations are split three ways. Models are fitted on the fit third, their
regularisation is chosen on the validation third, and the test third is scored
once at the end. Baselines are fitted on the same fit third, so every row of
the table is comparable.

Each perturbation's own target gene is excluded throughout: a knockdown
lowering its own target is free to predict and would flatter everything.

Usage:
    python scripts/fit_transfer.py K562=<a.h5ad> RPE1=<b.h5ad>
"""

import sys

import numpy as np

from pertctx.deltas import align, load_pseudobulk
from pertctx.metrics import HEADER, format_row
from pertctx.transfer import (
    FeatureAffine,
    FeatureScale,
    GlobalScale,
    PerGeneAffine,
    PerGeneScale,
    expression_features,
)

SEED = 0
SHRINKS = [0.0, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0]
RIDGES = [1e-4, 1e-3, 1e-2, 1e-1, 1.0]


def masked(arr, mask):
    """Blank the excluded entries so scoring skips them."""
    return np.where(mask, arr, np.nan)


def choose(model_cls, param_name, values, train, val):
    """Pick the regularisation that minimises validation MSE."""
    best, best_mse = None, np.inf
    for v in values:
        model = model_cls(**{param_name: v}).fit(**train)
        pred = masked(model.predict(val["d_src"]), val["mask"])
        truth = masked(val["d_tgt"], val["mask"])
        mse = float(np.nanmean((pred - truth) ** 2))
        if mse < best_mse:
            best, best_mse = v, mse
    return best


def run_direction(src_name, tgt_name, d_src, d_tgt, mask, phi, rng):
    n = d_src.shape[0]
    order = rng.permutation(n)
    third = n // 3
    i_fit, i_val, i_test = order[:third], order[third : 2 * third], order[2 * third :]

    def part(idx):
        return {
            "d_src": d_src[idx],
            "d_tgt": d_tgt[idx],
            "mask": mask[idx],
            "weights": mask[idx].astype(np.float64),
            "phi": phi,
        }

    fit, val, test = part(i_fit), part(i_val), part(i_test)
    truth = masked(test["d_tgt"], test["mask"])

    print(f"--- {src_name} -> {tgt_name}")
    print(f"    fit {len(i_fit)} | validate {len(i_val)} | test {len(i_test)} perturbations")

    shrink_scale = choose(PerGeneScale, "shrink", SHRINKS, fit, val)
    shrink_affine = choose(PerGeneAffine, "shrink", SHRINKS, fit, val)
    ridge = choose(FeatureScale, "ridge", RIDGES, fit, val)
    ridge_affine = choose(FeatureAffine, "ridge", RIDGES, fit, val)
    print(
        f"    chosen on validation: PerGeneScale shrink={shrink_scale}, "
        f"PerGeneAffine shrink={shrink_affine}, FeatureScale ridge={ridge}, "
        f"FeatureAffine ridge={ridge_affine}"
    )

    global_model = GlobalScale().fit(**fit)
    per_gene = PerGeneScale(shrink=shrink_scale).fit(**fit)
    affine = PerGeneAffine(shrink=shrink_affine).fit(**fit)
    feature = FeatureScale(ridge=ridge).fit(**fit)
    feature_affine = FeatureAffine(ridge=ridge_affine).fit(**fit)

    src_mean = np.nanmean(masked(fit["d_src"], fit["mask"]), axis=0)
    tgt_mean = np.nanmean(masked(fit["d_tgt"], fit["mask"]), axis=0)

    rows = [
        ("zero", np.zeros_like(test["d_src"])),
        ("source_mean", np.broadcast_to(src_mean, test["d_src"].shape)),
        ("target_mean [target]", np.broadcast_to(tgt_mean, test["d_src"].shape)),
        ("transfer (unscaled)", test["d_src"]),
        (f"M0 global scale {global_model.scale:.3f}", global_model.predict(test["d_src"])),
        ("M1 per-gene scale", per_gene.predict(test["d_src"])),
        ("M1b per-gene affine", affine.predict(test["d_src"])),
        ("M2 scale from expression", feature.predict(test["d_src"])),
        ("M2b scale+offset from expr", feature_affine.predict(test["d_src"])),
    ]

    print()
    print("    " + HEADER)
    for name, pred in rows:
        print("    " + format_row(name, masked(pred, test["mask"]), truth))

    print()
    print(
        f"    per-gene scale spread : median {np.median(per_gene.scales):.3f}, "
        f"10th {np.percentile(per_gene.scales, 10):.3f}, "
        f"90th {np.percentile(per_gene.scales, 90):.3f}"
    )
    print(
        f"    M2 scale spread       : median {np.median(feature.scales):.3f}, "
        f"10th {np.percentile(feature.scales, 10):.3f}, "
        f"90th {np.percentile(feature.scales, 90):.3f}"
    )
    k = phi.shape[1]
    print(
        f"    M2b offset spread     : median {np.median(feature_affine.offsets):+.3f}, "
        f"10th {np.percentile(feature_affine.offsets, 10):+.3f}, "
        f"90th {np.percentile(feature_affine.offsets, 90):+.3f}"
    )
    print(
        f"    M2b offset weights    : "
        f"intercept {feature_affine.weights_[k]:+.3f}, "
        f"tgt_expr {feature_affine.weights_[k + 1]:+.3f}, "
        f"src_expr {feature_affine.weights_[k + 2]:+.3f}, "
        f"-divergence {feature_affine.weights_[k + 3]:+.3f}"
    )
    print(
        f"    M2 feature weights    : "
        f"intercept {feature.weights_[0]:+.3f}, "
        f"tgt_expr {feature.weights_[1]:+.3f}, "
        f"src_expr {feature.weights_[2]:+.3f}, "
        f"-divergence {feature.weights_[3]:+.3f}"
    )
    print()


def main(args):
    if len(args) != 2 or any("=" not in a for a in args):
        print(__doc__)
        return 1
    (n1, p1), (n2, p2) = (a.split("=", 1) for a in args)
    al = align(load_pseudobulk(p1, n1), load_pseudobulk(p2, n2))

    expressed = al.expressed
    d_a = al.delta_a[:, expressed]
    d_b = al.delta_b[:, expressed]
    mask = al.target_gene_mask[:, expressed]
    base_a = al.baseline_a[expressed]
    base_b = al.baseline_b[expressed]

    print(f"perturbations : {len(al.targets):,}")
    print(f"expressed genes: {int(expressed.sum()):,}")
    print(f"noise floor v : {al.noise_var:.5f}")
    print()
    print("'vs zero' is the percentage of squared error removed relative to")
    print("predicting no change; negative is worse than saying nothing happened.")
    print()

    rng = np.random.default_rng(SEED)
    run_direction(n1, n2, d_a, d_b, mask, expression_features(base_a, base_b), rng)
    rng = np.random.default_rng(SEED)
    run_direction(n2, n1, d_b, d_a, mask, expression_features(base_b, base_a), rng)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
