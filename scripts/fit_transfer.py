"""Fit and score cross-cell-line transfer models against the baselines.

Perturbations are split three ways. Models are fitted on the fit third, their
regularisation is chosen on the validation third, and the test third is scored
once at the end. Baselines are fitted on the same fit third, so every row of
the table is comparable.

Each perturbation's own target gene is excluded throughout: a knockdown
lowering its own target is free to predict and would flatter everything.

M3 adds a per-perturbation knob set from DepMap essentiality of the knocked-
down gene. It is fitted twice: with line-specific essentiality (target line,
and target minus source) and, as the control, with only the all-line mean.
If the control does as well, the line-specific part adds nothing.

Pass --precision-weights to weight each perturbation in the fit by how well
it was measured, instead of giving every perturbation an equal say. Scoring
is unweighted either way, so the two runs are comparable.

Usage:
    python scripts/fit_transfer.py [--precision-weights|--reliability-weights] \
        [--seed N] K562=<a.h5ad> RPE1=<b.h5ad>

--seed picks a different random split of perturbations into fit, validation
and test; the default is 0.
"""

import sys

import numpy as np

from pertctx.config import load_config
from pertctx.deltas import align, load_pseudobulk
from pertctx.essentiality import transfer_features
from pertctx.metrics import HEADER, format_row, variance_explained
from pertctx.reliability import profile_noise, reliability
from pertctx.transfer import (
    EssentialityAffine,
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
KNOB_RIDGES = [1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0]

# Which essentiality columns each M3 variant sees. target minus source is
# kept with target rather than source, since source + difference = target
# exactly and all three together would be rank deficient.
KNOB_SETS = {
    "line": ["chronos_tgt", "chronos_tgt_minus_src"],
    "all-line": ["chronos_all_lines"],
}


def masked(arr, mask):
    """Blank the excluded entries so scoring skips them."""
    return np.where(mask, arr, np.nan)


def choose(model_cls, param_name, values, train, val):
    """Pick the regularisation that minimises validation MSE."""
    best, best_mse = None, np.inf
    for v in values:
        model = model_cls(**{param_name: v}).fit(**train)
        pred = masked(model.predict(**val), val["mask"])
        truth = masked(val["d_tgt"], val["mask"])
        mse = float(np.nanmean((pred - truth) ** 2))
        if mse < best_mse:
            best, best_mse = v, mse
    return best


def run_direction(
    src_name, tgt_name, d_src, d_tgt, mask, phi, rng, row_weight=None, ess=None, ess_names=None
):
    """row_weight gives each perturbation a say proportional to how well it
    was measured. Without it every perturbation counts equally, so one read
    from 20 cells carries the same weight as one from 500."""
    n = d_src.shape[0]
    order = rng.permutation(n)
    third = n // 3
    i_fit, i_val, i_test = order[:third], order[third : 2 * third], order[2 * third :]

    w = np.ones(n) if row_weight is None else row_weight

    def part(idx):
        return {
            "d_src": d_src[idx],
            "d_tgt": d_tgt[idx],
            "mask": mask[idx],
            # Scoring stays unweighted; only the fit is weighted, so the
            # two settings are graded on exactly the same test set.
            "weights": mask[idx].astype(np.float64) * w[idx][:, None],
            "phi": phi,
        }

    fit, val, test = part(i_fit), part(i_val), part(i_test)

    def with_knobs(split, idx, cols):
        return {**split, "pfeat": ess[idx][:, [ess_names.index(c) for c in cols]]}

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

    knobs = {}
    for label, cols in KNOB_SETS.items():
        kfit, kval = with_knobs(fit, i_fit, cols), with_knobs(val, i_val, cols)
        r = choose(
            lambda ridge: EssentialityAffine(shrink=shrink_affine, ridge=ridge),
            "ridge",
            KNOB_RIDGES,
            kfit,
            kval,
        )
        model = EssentialityAffine(shrink=shrink_affine, ridge=r).fit(**kfit)
        pred = model.predict(test["d_src"], pfeat=with_knobs(test, i_test, cols)["pfeat"])
        knobs[label] = (model, cols, r, pred)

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
        ("M3 DepMap knob (line)", knobs["line"][3]),
        ("M3 DepMap knob (all-line)", knobs["all-line"][3]),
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
    for label, (model, cols, r, _) in knobs.items():
        print(f"    M3 ({label}) ridge={r}, per 1 sd of each feature:")
        for c, g, b in zip(cols, model.gamma, model.beta, strict=True):
            print(f"      {c:24s} shared response x{1 + g:.3f}, own response x{1 + b:.3f}")

    # Where does the knob help? Split test perturbations by how differently
    # essential the gene is in the two lines.
    diff = np.abs(ess[i_test][:, ess_names.index("chronos_tgt_minus_src")])
    has = np.isfinite(diff)
    cuts = np.quantile(diff[has], [0.25, 0.5, 0.75])
    group = np.where(has, np.digitize(np.nan_to_num(diff), cuts), -1)
    labels = ["most alike", "2nd", "3rd", "most different"]
    compare = [
        ("M1b", affine.predict(test["d_src"])),
        ("M3 line", knobs["line"][3]),
        ("M3 all-line", knobs["all-line"][3]),
    ]
    print()
    print("    % error removed vs zero, by |essentiality difference| between lines:")
    heads = "".join(f"{n:>13s}" for n, _ in compare)
    print(f"    {'quartile':16s} {'n':>5s} {'|diff|':>8s}{heads}")
    for gi, name in [(i, labels[i]) for i in range(4)] + [(-1, "no DepMap score")]:
        sel = group == gi
        if not sel.any():
            continue
        span = f"{np.median(diff[sel]):.2f}" if gi >= 0 else "--"
        vals = "".join(
            f"{100 * variance_explained(masked(pr[sel], test['mask'][sel]), truth[sel]):12.1f}%"
            for _, pr in compare
        )
        print(f"    {name:16s} {sel.sum():5d} {span:>8s}{vals}")
    print()


def precision_weights(noise_var, control_cells, n_cells):
    """Each perturbation's say, proportional to 1 / its measurement noise.

    A pseudobulk profile over n cells has noise ~ v0 / n, so this is
    proportional to cell count. This turns out to be the wrong thing to
    weight by here: breaking an important gene kills cells, so the
    best-covered perturbations are the ones that did least. See
    docs/baselines.md.
    """
    noise = profile_noise(noise_var, control_cells, n_cells)
    w = 1.0 / noise
    return w / w.mean()


def reliability_weights(deltas, noise_var, control_cells, n_cells):
    """Each perturbation's say, proportional to the share of what was
    measured that is real signal rather than noise.

    Unlike precision this accounts for effect size as well as coverage, so a
    perturbation that did a lot with few cells still counts.
    """
    noise = profile_noise(noise_var, control_cells, n_cells)
    w = reliability(np.nanvar(deltas, axis=1), noise)
    return w / w.mean()


def main(args):
    global SEED
    if "--seed" in args:
        i = args.index("--seed")
        SEED = int(args[i + 1])
        args = args[:i] + args[i + 2 :]
    mode = "flat"
    for flag, name in (
        ("--precision-weights", "precision"),
        ("--reliability-weights", "reliability"),
    ):
        if flag in args:
            mode = name
            args = [a for a in args if a != flag]
    if len(args) != 2 or any("=" not in a for a in args):
        print(__doc__)
        return 1
    (n1, p1), (n2, p2) = (a.split("=", 1) for a in args)
    b1, b2 = load_pseudobulk(p1, n1), load_pseudobulk(p2, n2)
    al = align(b1, b2)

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

    w_a = w_b = None
    ctrl_a = np.median(b1.n_cells[b1.is_control])
    ctrl_b = np.median(b2.n_cells[b2.is_control])
    if mode == "precision":
        w_a = precision_weights(al.noise_var_a, ctrl_a, al.n_cells_a)
        w_b = precision_weights(al.noise_var_b, ctrl_b, al.n_cells_b)
    elif mode == "reliability":
        w_a = reliability_weights(np.where(mask, d_a, np.nan), al.noise_var_a, ctrl_a, al.n_cells_a)
        w_b = reliability_weights(np.where(mask, d_b, np.nan), al.noise_var_b, ctrl_b, al.n_cells_b)
    if w_a is not None:
        print(f"fitting weighted by {mode}; scoring is unweighted")
        print(
            f"weight spread  : A {w_a.min():.2f}-{w_a.max():.2f}, B {w_b.min():.2f}-{w_b.max():.2f}"
        )
        print()

    dm = load_config().paths.data_dir / "raw" / "depmap_24q4"
    paths = [dm / "CRISPRGeneEffect.csv", dm / "Gene.csv", dm / "Model.csv"]
    ess_ab, names, models = transfer_features(al.targets, n1, n2, *paths)
    ess_ba, _, _ = transfer_features(al.targets, n2, n1, *paths)
    print(f"DepMap stand-ins: {models}")
    print(f"perturbations with a DepMap score: {int(np.isfinite(ess_ab[:, 0]).sum())}")
    print()

    rng = np.random.default_rng(SEED)
    run_direction(
        n1, n2, d_a, d_b, mask, expression_features(base_a, base_b), rng, w_b, ess_ab, names
    )
    rng = np.random.default_rng(SEED)
    run_direction(
        n2, n1, d_b, d_a, mask, expression_features(base_b, base_a), rng, w_a, ess_ba, names
    )
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
