"""Same-stock test: does K562's own CRISPRi growth screen match its Perturb-seq?

Pre-registered in docs/predictions-same-stock.md (committed before the growth
data was fetched). Partial Spearman of response size with each essentiality
score, controlling for the DepMap all-line average:

  P_growth  Replogle 2022 K562 CRISPRi growth phenotype (gamma)   primary
  P_depmap  DepMap K562 Chronos, on the same genes                 comparator
  P_rpe1    DepMap RPE1 (RPE1-ss clones)                           positive control

2,000 bootstrap resamples of perturbations, seed 0, shared between P_growth
and P_depmap so their difference is paired. Without the growth table, only
the positive control runs.

The growth table is Replogle et al. 2022 supplementary file 11 or 12
(configs/data_sources.yaml), placed by hand and checked with
`pertctx data verify`. GAMMA_TABLE says which file, sheet and columns hold
gene-level K562 gamma. It is filled in after opening the file, and before
any gamma value is correlated with anything.

Usage:
    python scripts/check_same_stock.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).parent))
from check_depmap_profiles import response_size  # noqa: E402
from run_four_lines import screens  # noqa: E402

from pertctx.config import load_config  # noqa: E402
from pertctx.data.download import load_sources, verify  # noqa: E402
from pertctx.deltas import load_pseudobulk  # noqa: E402
from pertctx.essentiality import (  # noqa: E402
    ensembl_to_entrez,
    essentiality,
    line_models,
    load_gene_effect,
)
from pertctx.partial import boot_partial, partial_spearman  # noqa: E402
from pertctx.programs import symbol_to_ensembl  # noqa: E402
from pertctx.qc import clean  # noqa: E402

N_BOOT = 2000
# Filled in after opening the table: source name, sheet, gene column, gamma
# column, and whether rows are guides (averaged per gene) or genes.
GAMMA_TABLE = None


def interval(values):
    lo, hi = np.percentile(values, [2.5, 97.5])
    return float(lo), float(hi)


def load_gamma(data_dir):
    """Gene symbol -> K562 gamma, or None if the table is not in place."""
    if GAMMA_TABLE is None:
        return None
    src = load_sources()[GAMMA_TABLE["source"]]
    path = verify(src, data_dir)
    t = pd.read_excel(path, sheet_name=GAMMA_TABLE["sheet"])
    g = t[[GAMMA_TABLE["gene"], GAMMA_TABLE["gamma"]]].dropna()
    return g.groupby(GAMMA_TABLE["gene"])[GAMMA_TABLE["gamma"]].mean()


def main():
    data = load_config().paths.data_dir
    dm = data / "raw" / "depmap_24q4"
    ge = load_gene_effect(dm / "CRISPRGeneEffect.csv")
    e2z = ensembl_to_entrez(dm / "Gene.csv")
    paths = screens(data)
    rows = []

    # Positive control: RPE1's own DepMap score, partial on the all-line mean.
    targets, size = response_size(clean(load_pseudobulk(paths["RPE1"], "RPE1")))
    pan = essentiality(targets, ge, e2z)
    own = essentiality(targets, ge, e2z, line_models(dm / "Model.csv", ge, "RPE1"))
    ok = np.isfinite(size) & np.isfinite(pan) & np.isfinite(own)
    b = boot_partial(size[ok], [own[ok]], pan[ok], N_BOOT, seed=0)[:, 0]
    rows.append(
        {"stat": "P_rpe1", "n": int(ok.sum()), "value": partial_spearman(size, own, pan)}
        | dict(zip(("lo", "hi"), interval(b), strict=True))
    )

    gamma = load_gamma(data)
    if gamma is None:
        print("Growth table not in place: positive control only.")
    else:
        targets, size = response_size(clean(load_pseudobulk(paths["K562"], "K562")))
        pan = essentiality(targets, ge, e2z)
        dmk = essentiality(targets, ge, e2z, line_models(dm / "Model.csv", ge, "K562"))
        s2e = symbol_to_ensembl(dm / "Gene.csv")
        by_ens = {s2e[s]: v for s, v in gamma.items() if s in s2e}
        gam = np.array([by_ens.get(t, np.nan) for t in targets])
        ok = np.isfinite(size) & np.isfinite(pan) & np.isfinite(dmk) & np.isfinite(gam)
        print(f"K562 targets {len(targets)}, with gamma and DepMap {ok.sum()}")
        print(f"unmatched symbols: {sum(s not in s2e for s in gamma.index)} of {len(gamma)}")
        # Reading check, not a test: should be clearly negative.
        print(f"reading check, raw Spearman(size, gamma): {spearmanr(size[ok], gam[ok])[0]:+.3f}")
        b = boot_partial(size[ok], [gam[ok], dmk[ok]], pan[ok], N_BOOT, seed=0)
        for j, (name, y) in enumerate((("P_growth", gam), ("P_depmap", dmk))):
            rows.append(
                {"stat": name, "n": int(ok.sum()), "value": partial_spearman(size, y, pan)}
                | dict(zip(("lo", "hi"), interval(b[:, j]), strict=True))
            )
        diff = b[:, 0] - b[:, 1]
        rows.append(
            {"stat": "P_growth - P_depmap", "n": int(ok.sum()), "value": float(diff.mean())}
            | dict(zip(("lo", "hi"), interval(diff), strict=True))
        )

    df = pd.DataFrame(rows)
    df.to_csv(Path("results/four_lines") / "same_stock.csv", index=False)
    print(df.round(3).to_string(index=False))
    r = df.set_index("stat")
    print("\nrule 0, positive control:", "holds" if r.loc["P_rpe1", "hi"] < 0 else "FAILS")
    if "P_growth" in r.index:
        g, d = r.loc["P_growth"], r.loc["P_growth - P_depmap"]
        if g.hi < 0 and d.hi < 0:
            verdict = "rule 1: A supported (the source)"
        elif g.hi < 0:
            verdict = "rule 3: partial"
        else:
            verdict = "rule 2: B supported (the line)"
        print(verdict)
    return 0


if __name__ == "__main__":
    sys.exit(main())
