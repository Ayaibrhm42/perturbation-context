"""Is the transfer model overfitting, or too simple?

Two checks for M1b and M3 (line-specific DepMap knob):

  * training score vs test score. A model that memorises noise scores much
    better on the perturbations it was fitted on than on new ones.
  * a learning curve: the same, fitted on 25%, 50% and all of the fit third.
    If more training perturbations raise the test score, the model is limited
    by data (variance). If not, it is limited by its own form (bias).

Regularisation is re-chosen on the validation third at every size, as in
fit_transfer.py, and three random splits are shown.

Usage:
    python scripts/check_bias_variance.py <K562_bulk.h5ad> <RPE1_bulk.h5ad>
"""

import sys
from functools import partial
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import fit_transfer as ft  # noqa: E402

from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import align, load_pseudobulk  # noqa: E402
from pertctx.essentiality import transfer_features  # noqa: E402
from pertctx.metrics import variance_explained  # noqa: E402
from pertctx.transfer import EssentialityAffine, PerGeneAffine  # noqa: E402

FRACTIONS = (0.25, 0.5, 1.0)
SPLITS = 3


def pct(pred, truth, mask):
    return 100 * variance_explained(np.where(mask, pred, np.nan), np.where(mask, truth, np.nan))


def run(src, tgt, x, y, mask, pf):
    print(f"--- {src} -> {tgt}")
    heads = ["M1b train", "M1b test", "M3 train", "M3 test"]
    print(f"  {'train perts':>11s} " + " ".join(f"{h:>9s}" for h in heads))

    def part(idx):
        return {
            "d_src": x[idx],
            "d_tgt": y[idx],
            "mask": mask[idx],
            "weights": mask[idx].astype(float),
            "pfeat": pf[idx],
        }

    for seed in range(SPLITS):
        order = np.random.default_rng(seed).permutation(len(x))
        third = len(x) // 3
        i_fit, i_val, i_test = order[:third], order[third : 2 * third], order[2 * third :]
        for frac in FRACTIONS:
            sub = i_fit[: int(frac * len(i_fit))]
            fit, val = part(sub), part(i_val)
            shrink = ft.choose(PerGeneAffine, "shrink", ft.SHRINKS, fit, val)
            knob = partial(EssentialityAffine, shrink=shrink)
            ridge = ft.choose(knob, "ridge", ft.KNOB_RIDGES, fit, val)
            m1 = PerGeneAffine(shrink=shrink).fit(**fit)
            m3 = knob(ridge=ridge).fit(**fit)
            row = [
                pct(m1.predict(x[sub]), y[sub], mask[sub]),
                pct(m1.predict(x[i_test]), y[i_test], mask[i_test]),
                pct(m3.predict(x[sub], pfeat=pf[sub]), y[sub], mask[sub]),
                pct(m3.predict(x[i_test], pfeat=pf[i_test]), y[i_test], mask[i_test]),
            ]
            cells = " ".join(f"{v:8.1f}%" for v in row)
            print(f"  {len(sub):11d} {cells}   (split {seed}, shrink {shrink})")


def main(path_a, path_b):
    al = align(load_pseudobulk(path_a, "K562"), load_pseudobulk(path_b, "RPE1"))
    e = al.expressed
    d_a, d_b, mask = al.delta_a[:, e], al.delta_b[:, e], al.target_gene_mask[:, e]
    dm = load_config().paths.data_dir / "raw" / "depmap_24q4"
    paths = [dm / "CRISPRGeneEffect.csv", dm / "Gene.csv", dm / "Model.csv"]
    cols = ft.KNOB_SETS["line"]
    for src, tgt, x, y in [("K562", "RPE1", d_a, d_b), ("RPE1", "K562", d_b, d_a)]:
        ess, names, _ = transfer_features(al.targets, src, tgt, *paths)
        run(src, tgt, x, y, mask, ess[:, [names.index(c) for c in cols]])
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    sys.exit(main(sys.argv[1], sys.argv[2]))
