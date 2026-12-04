"""Exploratory follow-up to the same-stock test: is it just knockdown strength?

Reading rule in docs/predictions-same-stock.md ("Follow-up"), written before
this was run. P_growth is recomputed controlling for the DepMap all-line
average and for knockdown strength: the fraction of the target's own mRNA
left in its Perturb-seq profile, where the target is expressed.

Usage:
    python scripts/check_same_stock_knockdown.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from check_depmap_profiles import response_size  # noqa: E402
from check_same_stock import N_BOOT, interval, load_gamma  # noqa: E402
from check_same_stock_crossline import p_growth  # noqa: E402
from run_four_lines import screens  # noqa: E402
from run_programs import CUT, one_row_per_target  # noqa: E402

from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import load_pseudobulk  # noqa: E402
from pertctx.essentiality import ensembl_to_entrez, essentiality, load_gene_effect  # noqa: E402
from pertctx.partial import boot_partial, partial_spearman  # noqa: E402
from pertctx.programs import symbol_to_ensembl  # noqa: E402
from pertctx.qc import clean  # noqa: E402


def knockdown_left(bulk):
    """Targets (same order as response_size) and fraction of target mRNA left."""
    base = bulk.log_expr[bulk.is_control].mean(axis=0)
    col = {g: j for j, g in enumerate(bulk.genes)}
    r = one_row_per_target(bulk)
    left = np.full(len(r), np.nan)
    for k, i in enumerate(r):
        j = col.get(bulk.targets[i])
        if j is not None and base[j] > CUT:
            left[k] = np.expm1(bulk.log_expr[i, j]) / np.expm1(base[j])
    return bulk.targets[r], left


def main():
    data = load_config().paths.data_dir
    dm = data / "raw" / "depmap_24q4"
    ge = load_gene_effect(dm / "CRISPRGeneEffect.csv")
    e2z = ensembl_to_entrez(dm / "Gene.csv")
    bulk = clean(load_pseudobulk(screens(data)["K562"], "K562"))
    targets, size = response_size(bulk)
    t2, left = knockdown_left(bulk)
    assert list(targets) == list(t2)
    pan = essentiality(targets, ge, e2z)
    s2e = symbol_to_ensembl(dm / "Gene.csv")
    by_ens = {s2e[s]: v for s, v in load_gamma(data).items() if s in s2e}
    gam = np.array([by_ens.get(t, np.nan) for t in targets])

    rows = []
    for label, z in (
        ("all-line only", pan),
        ("all-line + knockdown", np.column_stack([pan, left])),
    ):
        zz = z.reshape(len(size), -1)
        ok = np.isfinite(size) & np.isfinite(gam) & np.all(np.isfinite(zz), axis=1)
        b = boot_partial(size[ok], [gam[ok]], zz[ok], N_BOOT, seed=0)[:, 0]
        lo, hi = interval(b)
        value = partial_spearman(size[ok], gam[ok], zz[ok])
        rows.append({"controls": label, "n": int(ok.sum()), "value": value, "lo": lo, "hi": hi})
    df = pd.DataFrame(rows)
    df.to_csv(Path("results/four_lines") / "same_stock_knockdown.csv", index=False)
    print(df.round(3).to_string(index=False))
    v = df.iloc[1]
    if v.hi < 0 and v.value <= p_growth() / 2:
        print("knockdown does not explain it")
    elif v.lo <= 0 <= v.hi:
        print("knockdown explains it")
    else:
        print("partly")
    return 0


if __name__ == "__main__":
    sys.exit(main())
