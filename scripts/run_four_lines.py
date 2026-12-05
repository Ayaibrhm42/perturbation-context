"""Fit M1b and M3 in all 12 directions between K562, RPE1, HepG2 and Jurkat.

This is the run that docs/predictions-p53.md was written for. Models, grids,
splits and scoring are those of fit_transfer.py, frozen before HepG2 and
Jurkat were analysed. Four versions are run, as the amendments require:

  main               cleaning rules of Amendment 1, random splits
  no_knockdown_rule  without rule 1 (failed knockdowns kept)
  min25              rule 1, and at least 25 cells in both lines
  grouped            rule 1, splits keeping protein complexes together (Amendment 3)

Every test score is written to a table, one row per version, direction,
seed, model and subset of test perturbations. Nothing here decides whether a
prediction passed; scripts/score_predictions.py reads the table and applies
the written rules.

Usage:
    python scripts/run_four_lines.py [--versions main,grouped] [--out results/four_lines]
"""

import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import fit_transfer as ft  # noqa: E402

from pertctx.complexes import complex_groups, group_thirds, load_complexes  # noqa: E402
from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import align, load_pseudobulk  # noqa: E402
from pertctx.essentiality import transfer_features  # noqa: E402
from pertctx.metrics import variance_explained  # noqa: E402
from pertctx.qc import clean  # noqa: E402
from pertctx.transfer import EssentialityAffine, PerGeneAffine, oracle_knobs  # noqa: E402

SEEDS = range(5)
VERSIONS = {
    "main": {"knockdown": True, "min_cells": 0, "split": "random"},
    "no_knockdown_rule": {"knockdown": False, "min_cells": 0, "split": "random"},
    "min25": {"knockdown": True, "min_cells": 25, "split": "random"},
    "grouped": {"knockdown": True, "min_cells": 0, "split": "grouped"},
}


def screens(data):
    return {
        "K562": data / "raw" / "replogle2022" / "K562_essential_raw_bulk_01.h5ad",
        "RPE1": data / "raw" / "replogle2022" / "rpe1_raw_bulk_01.h5ad",
        "HepG2": data / "processed" / "nadig2025" / "hepg2_raw_bulk.h5ad",
        "Jurkat": data / "processed" / "nadig2025" / "jurkat_raw_bulk.h5ad",
    }


def pct(pred, truth, mask):
    return 100 * variance_explained(np.where(mask, pred, np.nan), np.where(mask, truth, np.nan))


def split(n, groups, kind, seed):
    rng = np.random.default_rng(seed)
    if kind == "grouped":
        return group_thirds(groups, rng)
    order = rng.permutation(n)  # as fit_transfer.run_direction
    third = n // 3
    return order[:third], order[third : 2 * third], order[2 * third :]


def most_different(ess, names, i_test):
    """The top quarter of test perturbations by |essentiality difference|,
    cut exactly as in fit_transfer.run_direction."""
    diff = np.abs(ess[i_test][:, names.index("chronos_tgt_minus_src")])
    has = np.isfinite(diff)
    cuts = np.quantile(diff[has], [0.25, 0.5, 0.75])
    return has & (np.digitize(np.nan_to_num(diff), cuts) == 3)


def one_split(x, y, mask, ess, names, i_fit, i_val, i_test, slopes=False, knob_sets=None):
    """Test predictions of M1b, both M3 variants and the oracle.

    With slopes=True, also returns each fitted model's slope on the source
    delta (prediction = intercept + slope * source), for pertctx.capture.
    knob_sets maps an M3 label to the ess columns its knob sees; the default
    is fit_transfer.KNOB_SETS.
    """

    def part(idx, pf=None):
        d = {"d_src": x[idx], "d_tgt": y[idx], "mask": mask[idx], "weights": mask[idx] * 1.0}
        return d if pf is None else {**d, "pfeat": pf[idx]}

    fit, val = part(i_fit), part(i_val)
    shrink = ft.choose(PerGeneAffine, "shrink", ft.SHRINKS, fit, val)
    affine = PerGeneAffine(shrink=shrink).fit(**fit)
    preds = {"M1b": affine.predict(x[i_test])}
    slope = {"M1b": np.broadcast_to(affine.scales, x[i_test].shape)}
    for label, cols in (knob_sets or ft.KNOB_SETS).items():
        pf = ess[:, [names.index(c) for c in cols]]
        kfit, kval = part(i_fit, pf), part(i_val, pf)

        def model(ridge, shrink=shrink):
            return EssentialityAffine(shrink=shrink, ridge=ridge)

        ridge = ft.choose(model, "ridge", ft.KNOB_RIDGES, kfit, kval)
        m3 = model(ridge).fit(**kfit)
        preds[f"M3 {label}"] = m3.predict(x[i_test], pfeat=pf[i_test])
        ones, zeros = np.ones_like(x[i_test]), np.zeros_like(x[i_test])
        slope[f"M3 {label}"] = m3.predict(ones, pfeat=pf[i_test]) - m3.predict(
            zeros, pfeat=pf[i_test]
        )
    preds["oracle"], knobs = oracle_knobs(
        affine.offsets, affine.scales, x[i_test], y[i_test], mask[i_test]
    )
    slope["oracle"] = knobs[:, 1:2] * affine.scales[None, :]
    return (preds, slope) if slopes else preds


def main(args):
    versions = list(VERSIONS)
    out = Path("results/four_lines")
    if "--versions" in args:
        versions = args[args.index("--versions") + 1].split(",")
    if "--out" in args:
        out = Path(args[args.index("--out") + 1])
    out.mkdir(parents=True, exist_ok=True)

    data = load_config().paths.data_dir
    dm = data / "raw" / "depmap_24q4"
    paths = [dm / "CRISPRGeneEffect.csv", dm / "Gene.csv", dm / "Model.csv"]
    complexes = load_complexes(data / "raw" / "complex_portal_2026-11-20" / "9606.tsv", paths[1])
    raw = {name: load_pseudobulk(p, name) for name, p in screens(data).items()}

    rows, info = [], []
    for version in versions:
        v = VERSIONS[version]
        rules = {"knockdown": v["knockdown"], "min_cells": v["min_cells"]}
        bulks = {n: clean(b, **rules) for n, b in raw.items()}
        for a, b in combinations(raw, 2):
            al = align(bulks[a], bulks[b])
            e = al.expressed
            deltas = {a: al.delta_a[:, e], b: al.delta_b[:, e]}
            mask = al.target_gene_mask[:, e]
            groups = complex_groups(al.targets, complexes)
            for src, tgt in [(a, b), (b, a)]:
                x, y = deltas[src], deltas[tgt]
                ess, names, models = transfer_features(al.targets, src, tgt, *paths)
                info.append(
                    {
                        "version": version,
                        "source": src,
                        "target": tgt,
                        "perturbations": len(al.targets),
                        "genes": int(e.sum()),
                        "with_depmap": int(np.isfinite(ess[:, 0]).sum()),
                        "unmatched_guides": al.n_unmatched_guides,
                        "depmap_models": str(models),
                    }
                )
                for seed in SEEDS:
                    i_fit, i_val, i_test = split(len(x), groups, v["split"], seed)
                    preds = one_split(x, y, mask, ess, names, i_fit, i_val, i_test)
                    top = most_different(ess, names, i_test)
                    subsets = {"all": np.ones(len(i_test), bool), "most_different": top}
                    for model, pred in preds.items():
                        for subset, sel in subsets.items():
                            r = i_test[sel]
                            rows.append(
                                {
                                    "version": version,
                                    "source": src,
                                    "target": tgt,
                                    "seed": seed,
                                    "model": model,
                                    "subset": subset,
                                    "n_test": int(sel.sum()),
                                    "pct": pct(pred[sel], y[r], mask[r]),
                                }
                            )
                print(f"{version:18s} {src:>6s} -> {tgt:6s} done", flush=True)
        pd.DataFrame(rows).to_csv(out / "scores.csv", index=False)
        pd.DataFrame(info).to_csv(out / "directions.csv", index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
