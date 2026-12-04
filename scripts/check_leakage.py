"""Do the transfer scores depend on near-duplicate perturbations?

Knocking down two subunits of the same protein complex gives similar
responses. With random splits, a test perturbation often has a complex
partner in the fit set, which makes the test easier than "an unseen
perturbation" suggests. This refits M1b and M3 exactly as fit_transfer.py
does, but with grouped splits: perturbations linked by a shared Complex
Portal complex (connected components) are kept on one side of every split.

Both kinds of split are run with the same five seeds and the same
regularisation grids, and test scores are shown overall and separately for
perturbations that belong to a complex and those that do not. If the scores
on complex members fall when their partners are taken out of the fit set,
the random-split numbers were flattered.

Usage:
    python scripts/check_leakage.py <K562_bulk.h5ad> <RPE1_bulk.h5ad>
"""

import sys
from functools import partial
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import fit_transfer as ft  # noqa: E402

from pertctx.complexes import complex_groups, group_thirds, load_complexes  # noqa: E402
from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import align, load_pseudobulk  # noqa: E402
from pertctx.essentiality import transfer_features  # noqa: E402
from pertctx.metrics import variance_explained  # noqa: E402
from pertctx.transfer import EssentialityAffine, PerGeneAffine  # noqa: E402

SEEDS = range(5)
MODELS = ("M1b", "M3 line", "M3 all-line")


def pct(pred, truth, mask):
    return 100 * variance_explained(np.where(mask, pred, np.nan), np.where(mask, truth, np.nan))


def random_thirds(n, rng):
    order = rng.permutation(n)
    third = n // 3
    return order[:third], order[third : 2 * third], order[2 * third :]


def fit_and_score(x, y, mask, knobs, i_fit, i_val, i_test):
    """Test predictions of M1b and both M3 variants, tuned as fit_transfer.py."""

    def part(idx, pf=None):
        d = {"d_src": x[idx], "d_tgt": y[idx], "mask": mask[idx], "weights": mask[idx] * 1.0}
        return d if pf is None else {**d, "pfeat": pf[idx]}

    fit, val = part(i_fit), part(i_val)
    shrink = ft.choose(PerGeneAffine, "shrink", ft.SHRINKS, fit, val)
    preds = {"M1b": PerGeneAffine(shrink=shrink).fit(**fit).predict(x[i_test])}
    for label, pf in knobs.items():
        kfit, kval = part(i_fit, pf), part(i_val, pf)
        model = partial(EssentialityAffine, shrink=shrink)
        ridge = ft.choose(model, "ridge", ft.KNOB_RIDGES, kfit, kval)
        m3 = model(ridge=ridge).fit(**kfit)
        preds[f"M3 {label}"] = m3.predict(x[i_test], pfeat=pf[i_test])
    return preds


def run(src, tgt, x, y, mask, knobs, groups):
    in_complex = np.bincount(groups)[groups] > 1
    subsets = {"all": None, "in a complex": True, "no complex": False}
    scores = {(s, m, sub): [] for s in ("random", "grouped") for m in MODELS for sub in subsets}
    exposed = []
    for seed in SEEDS:
        splits = {
            "random": random_thirds(len(x), np.random.default_rng(seed)),
            "grouped": group_thirds(groups, np.random.default_rng(seed)),
        }
        for kind, (i_fit, i_val, i_test) in splits.items():
            if kind == "random":
                # Share of test complex members with a partner in the fit set.
                fit_groups = set(groups[i_fit])
                members = i_test[in_complex[i_test]]
                exposed.append(np.mean([groups[i] in fit_groups for i in members]))
            preds = fit_and_score(x, y, mask, knobs, i_fit, i_val, i_test)
            for name, pred in preds.items():
                for sub, flag in subsets.items():
                    sel = np.ones(len(i_test), bool) if flag is None else in_complex[i_test] == flag
                    rows = i_test[sel]
                    scores[(kind, name, sub)].append(pct(pred[sel], y[rows], mask[rows]))

    print(f"--- {src} -> {tgt}")
    print(
        f"    random splits: {100 * np.mean(exposed):.0f}% of test complex members "
        f"had a complex partner in the fit set (grouped: 0% by construction)"
    )
    print("    % error removed vs zero on the test third, mean over 5 seeds (min-max)")
    print(f"    {'model':12s} {'test perts':14s} {'random':>18s} {'grouped':>18s} {'drop':>7s}")
    for m in MODELS:
        for sub in subsets:
            r, g = scores[("random", m, sub)], scores[("grouped", m, sub)]
            cell = [f"{np.mean(v):5.1f} ({min(v):5.1f}-{max(v):5.1f})" for v in (r, g)]
            drop = np.mean(r) - np.mean(g)
            print(f"    {m:12s} {sub:14s} {cell[0]:>18s} {cell[1]:>18s} {drop:+7.1f}")
    print()


def main(path_a, path_b):
    al = align(load_pseudobulk(path_a, "K562"), load_pseudobulk(path_b, "RPE1"))
    e = al.expressed
    d_a, d_b, mask = al.delta_a[:, e], al.delta_b[:, e], al.target_gene_mask[:, e]

    raw = load_config().paths.data_dir / "raw"
    dm = raw / "depmap_24q4"
    complexes = load_complexes(raw / "complex_portal_2026-11-20" / "9606.tsv", dm / "Gene.csv")
    groups = complex_groups(al.targets, complexes)
    sizes = np.bincount(groups)
    print(f"perturbations            : {len(groups):,}")
    print(f"complexes (2+ genes)     : {len(complexes):,}")
    print(f"in a complex with another: {int((sizes[groups] > 1).sum()):,}")
    print(f"groups                   : {len(sizes):,}; largest {sorted(sizes)[-5:][::-1]}")
    print()

    paths = [dm / "CRISPRGeneEffect.csv", dm / "Gene.csv", dm / "Model.csv"]
    for src, tgt, x, y in [("K562", "RPE1", d_a, d_b), ("RPE1", "K562", d_b, d_a)]:
        ess, names, _ = transfer_features(al.targets, src, tgt, *paths)
        knobs = {
            label: ess[:, [names.index(c) for c in cols]] for label, cols in ft.KNOB_SETS.items()
        }
        run(src, tgt, x, y, mask, knobs, groups)
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    sys.exit(main(sys.argv[1], sys.argv[2]))
