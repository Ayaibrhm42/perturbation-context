"""Does K562's CRISPRi growth screen make a better knob for M3 than DepMap?

Pre-registered in docs/predictions-growth-knob.md (committed before any model
was fitted with gamma). Everything is as in measure_capture.py; only M3's
knob input changes. Four knobs: DepMap line-specific ("line"), DepMap
all-line average ("all-line"), K562 CRISPRi gamma ("growth"), and gamma plus
the all-line average ("growth + all-line"). Gamma is K562's, used in every
direction; a perturbation without gamma gets a neutral knob.

Writes results/four_lines/growth_knob.csv (one row per direction, seed and
model) and prints the reading-rule verdicts.

Usage:
    python scripts/check_growth_knob.py
"""

import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from check_same_stock import load_gamma  # noqa: E402
from measure_capture import profile_noise  # noqa: E402
from run_four_lines import one_split, screens, split  # noqa: E402

from pertctx.capture import captured  # noqa: E402
from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import align, load_pseudobulk  # noqa: E402
from pertctx.essentiality import transfer_features  # noqa: E402
from pertctx.programs import symbol_to_ensembl  # noqa: E402
from pertctx.qc import clean  # noqa: E402

KNOBS = {
    "line": ["chronos_tgt", "chronos_tgt_minus_src"],
    "all-line": ["chronos_all_lines"],
    "growth": ["k562_crispri_gamma"],
    "growth + all-line": ["k562_crispri_gamma", "chronos_all_lines"],
}
MODELS = ["M1b"] + [f"M3 {k}" for k in KNOBS] + ["oracle"]


def verdict(diff, wins, n):
    if diff >= 0.5 and wins >= 9:
        return "better knob"
    if diff <= -0.5 and wins <= n - 9:
        return "worse knob"
    return "no clear difference"


def main():
    data = load_config().paths.data_dir
    dm = data / "raw" / "depmap_24q4"
    paths = [dm / "CRISPRGeneEffect.csv", dm / "Gene.csv", dm / "Model.csv"]
    s2e = symbol_to_ensembl(dm / "Gene.csv")
    gamma = {s2e[s]: v for s, v in load_gamma(data).items() if s in s2e}
    bulks = {n: clean(load_pseudobulk(p, n)) for n, p in screens(data).items()}

    rows, matched = [], []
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
        gam = np.array([gamma.get(t, np.nan) for t in al.targets])
        for src, tgt in [(a, b), (b, a)]:
            x, y = d[src], d[tgt]
            ess, names, _ = transfer_features(al.targets, src, tgt, *paths)
            ess, names = np.column_stack([ess, gam]), [*names, "k562_crispri_gamma"]
            matched.append(
                {
                    "source": src,
                    "target": tgt,
                    "perturbations": len(gam),
                    "with_gamma": int(np.isfinite(gam).sum()),
                }
            )
            for seed in range(5):
                i_fit, i_val, i_test = split(len(x), None, "random", seed)
                preds, slopes = one_split(
                    x, y, mask, ess, names, i_fit, i_val, i_test, slopes=True, knob_sets=KNOBS
                )
                for model in MODELS:
                    out = captured(
                        y[i_test],
                        preds[model],
                        slopes[model],
                        v[tgt][i_test],
                        v[src][i_test],
                        mask[i_test],
                    )
                    rows.append({"source": src, "target": tgt, "seed": seed, "model": model, **out})
            print(f"{src} -> {tgt} done", flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(Path("results/four_lines") / "growth_knob.csv", index=False)
    print(pd.DataFrame(matched).to_string(index=False))

    tot = df.groupby(["source", "target", "model"])[["signal", "unexplained"]].sum()
    tot["captured %"] = 100 * (1 - tot.unexplained / tot.signal)
    wide = tot["captured %"].unstack("model")[MODELS]
    print("\n% of the target's real (noise-free) response captured, 5 seeds pooled:")
    print(wide.round(1).to_string())
    print("\nmean over the 12 directions:")
    print(wide.mean().round(1).to_string())

    n = len(wide)
    for label, new, old in (
        ("primary  (growth vs line)", "M3 growth", "M3 line"),
        ("secondary (growth + all-line vs all-line)", "M3 growth + all-line", "M3 all-line"),
    ):
        gap = wide[new] - wide[old]
        g, w = float(gap.mean()), int((gap > 0).sum())
        print(f"\n{label}: mean gain {g:+.2f} points, higher in {w} of {n}: {verdict(g, w, n)}")

    into = wide.xs("K562", level="target")
    print("\ninto K562 (gamma is the target's own screen):")
    print(into[["M1b", "M3 line", "M3 growth", "oracle"]].round(1).to_string())
    closes = 100 * (wide["M3 growth"] - wide["M3 line"]) / (wide["oracle"] - wide["M3 line"])
    print(f"\nshare of M3 line's gap to the perfect knob closed by growth: {closes.mean():.1f}%")
    return 0


if __name__ == "__main__":
    sys.exit(main())
