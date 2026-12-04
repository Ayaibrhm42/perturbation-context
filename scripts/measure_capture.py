"""How much of each line's real response do the models capture?

For all 12 directions (main version: cleaning rules, random splits, seeds
0-4), each model's test predictions are scored with pertctx.capture: the
share of the target's noise-free response the prediction gets right. Noise
variances are per gene and per profile: each gene's spread across control
profiles, scaled by control cells / perturbation cells.

Models: copying the source unchanged, M1b, M3 with each knob, and the
perfect-knob oracle. The oracle sets two numbers per test perturbation from
that perturbation's own target data, so it is a ceiling for the knob form,
not a model.

Usage:
    python scripts/measure_capture.py
"""

import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from check_hepg2_noise import gene_noise  # noqa: E402
from run_four_lines import one_split, screens, split  # noqa: E402

from pertctx.capture import captured  # noqa: E402
from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import align, load_pseudobulk  # noqa: E402
from pertctx.essentiality import transfer_features  # noqa: E402
from pertctx.qc import clean  # noqa: E402


def profile_noise(bulk, genes, n_cells):
    var, ctrl = gene_noise(bulk)
    return np.array([var[g] for g in genes])[None, :] * ctrl / n_cells[:, None]


def main():
    data = load_config().paths.data_dir
    dm = data / "raw" / "depmap_24q4"
    paths = [dm / "CRISPRGeneEffect.csv", dm / "Gene.csv", dm / "Model.csv"]
    bulks = {n: clean(load_pseudobulk(p, n)) for n, p in screens(data).items()}
    rows = []
    for a, b in combinations(bulks, 2):
        al = align(bulks[a], bulks[b])
        e = al.expressed
        genes = al.genes[e]
        d = {a: al.delta_a[:, e], b: al.delta_b[:, e]}
        v = {
            a: profile_noise(bulks[a], genes, al.n_cells_a),
            b: profile_noise(bulks[b], genes, al.n_cells_b),
        }
        mask = al.target_gene_mask[:, e]
        for src, tgt in [(a, b), (b, a)]:
            x, y = d[src], d[tgt]
            ess, names, _ = transfer_features(al.targets, src, tgt, *paths)
            for seed in range(5):
                i_fit, i_val, i_test = split(len(x), None, "random", seed)
                preds, slopes = one_split(x, y, mask, ess, names, i_fit, i_val, i_test, slopes=True)
                preds["copy source"], slopes["copy source"] = x[i_test], 1.0
                for model, pred in preds.items():
                    out = captured(
                        y[i_test],
                        pred,
                        slopes[model],
                        v[tgt][i_test],
                        v[src][i_test],
                        mask[i_test],
                    )
                    rows.append({"source": src, "target": tgt, "seed": seed, "model": model, **out})
            print(f"{src} -> {tgt} done", flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(Path("results/four_lines") / "capture.csv", index=False)
    tot = df.groupby(["source", "target", "model"])[["signal", "unexplained"]].sum()
    tot["captured %"] = 100 * (1 - tot.unexplained / tot.signal)
    wide = tot["captured %"].unstack("model")
    wide = wide[["copy source", "M1b", "M3 all-line", "M3 line", "oracle"]]
    miss = 100 - wide["M1b"]
    wide["M3 line recovers % of M1b miss"] = 100 * (wide["M3 line"] - wide["M1b"]) / miss
    wide["perfect knob could"] = 100 * (wide["oracle"] - wide["M1b"]) / miss
    print("\n% of the target's real (noise-free) response captured, 5 seeds pooled:")
    print(wide.round(1).to_string())
    print("\nmean over the 12 directions:")
    print(wide.mean().round(1).to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
