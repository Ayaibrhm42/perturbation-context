"""Can something other than essentiality set M3's knob?

Pre-registered in docs/predictions-other-knobs.md (committed before any
model was fitted with these knobs). Everything is as in check_growth_knob.py;
the baseline is its best model, M3 with K562 CRISPRi gamma plus the DepMap
all-line average. Two new kinds of knob input, both from data in hand:

  expression   log mean expression of the knocked-down gene in the target
               line's control cells, and target minus source
  source size  noise-corrected size of the source response:
               sqrt(max(0, mean over scored genes of delta^2 - noise)),
               the knocked-down gene left out

Writes results/four_lines/other_knobs.csv and prints the verdicts.

Usage:
    python scripts/check_other_knobs.py
"""

import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from check_growth_knob import verdict  # noqa: E402
from check_same_stock import load_gamma  # noqa: E402
from measure_capture import profile_noise  # noqa: E402
from run_four_lines import one_split, screens, split  # noqa: E402

from pertctx.capture import captured  # noqa: E402
from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import align, load_pseudobulk  # noqa: E402
from pertctx.essentiality import transfer_features  # noqa: E402
from pertctx.programs import symbol_to_ensembl  # noqa: E402
from pertctx.qc import clean  # noqa: E402

BASE = ["k562_crispri_gamma", "chronos_all_lines"]
EXPR = ["expr_tgt", "expr_tgt_minus_src"]
SIZE = ["source_size"]
KNOBS = {
    "growth + all-line": BASE,
    "+ expression": BASE + EXPR,
    "+ source size": BASE + SIZE,
    "+ both": BASE + EXPR + SIZE,
}
MODELS = ["M1b"] + [f"M3 {k}" for k in KNOBS] + ["oracle"]


def own_expression(targets, genes, baseline):
    """Control-mean log expression of each perturbation's own target gene."""
    col = {g: j for j, g in enumerate(genes)}
    return np.array([baseline[col[t]] if t in col else np.nan for t in targets])


def source_size(x, noise, mask):
    """Noise-corrected root-mean-square size of each source response."""
    ms = np.nanmean(np.where(mask, x**2 - noise, np.nan), axis=1)
    return np.sqrt(np.clip(ms, 0, None))


def main():
    data = load_config().paths.data_dir
    dm = data / "raw" / "depmap_24q4"
    paths = [dm / "CRISPRGeneEffect.csv", dm / "Gene.csv", dm / "Model.csv"]
    s2e = symbol_to_ensembl(dm / "Gene.csv")
    gamma = {s2e[s]: v for s, v in load_gamma(data).items() if s in s2e}
    bulks = {n: clean(load_pseudobulk(p, n)) for n, p in screens(data).items()}

    rows, info = [], []
    for a, b in combinations(bulks, 2):
        al = align(bulks[a], bulks[b])
        e = al.expressed
        genes = al.genes[e]
        d = {a: al.delta_a[:, e], b: al.delta_b[:, e]}
        v = {
            a: profile_noise(bulks[a], genes, al.n_cells_a),
            b: profile_noise(bulks[b], genes, al.n_cells_b),
        }
        expr = {
            a: own_expression(al.targets, al.genes, al.baseline_a),
            b: own_expression(al.targets, al.genes, al.baseline_b),
        }
        mask = al.target_gene_mask[:, e]
        gam = np.array([gamma.get(t, np.nan) for t in al.targets])
        for src, tgt in [(a, b), (b, a)]:
            x, y = d[src], d[tgt]
            ess, names, _ = transfer_features(al.targets, src, tgt, *paths)
            size = source_size(x, v[src], mask)
            extra = [gam, expr[tgt], expr[tgt] - expr[src], size]
            ess = np.column_stack([ess, *extra])
            names = [*names, "k562_crispri_gamma", *EXPR, *SIZE]
            info.append(
                {
                    "source": src,
                    "target": tgt,
                    "with_expression": int(np.isfinite(expr[tgt] - expr[src]).sum()),
                    "with_size": int(np.isfinite(size).sum()),
                    "perturbations": len(size),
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
    df.to_csv(Path("results/four_lines") / "other_knobs.csv", index=False)
    print(pd.DataFrame(info).to_string(index=False))

    tot = df.groupby(["source", "target", "model"])[["signal", "unexplained"]].sum()
    tot["captured %"] = 100 * (1 - tot.unexplained / tot.signal)
    wide = tot["captured %"].unstack("model")[MODELS]
    print("\n% of the target's real (noise-free) response captured, 5 seeds pooled:")
    print(wide.round(1).to_string())
    print("\nmean over the 12 directions:")
    print(wide.mean().round(1).to_string())

    n, old = len(wide), "M3 growth + all-line"
    for label, new in (
        ("primary  (+ both)", "M3 + both"),
        ("secondary (+ expression)", "M3 + expression"),
        ("secondary (+ source size)", "M3 + source size"),
    ):
        gap = wide[new] - wide[old]
        g, w = float(gap.mean()), int((gap > 0).sum())
        print(f"{label}: mean gain {g:+.2f} points, higher in {w} of {n}: {verdict(g, w, n)}")
    closes = 100 * (wide["M3 + both"] - wide[old]) / (wide["oracle"] - wide[old])
    print(f"\nshare of the gap to the perfect knob closed by + both: {closes.mean():.1f}%")
    return 0


if __name__ == "__main__":
    sys.exit(main())
