"""Checks 3.4-3.7 on the recomputed compartments (Amendment 1 of
docs/data-quality.md), with the thresholds unchanged.

A gene's value is that of the 500 kb bin holding its GENCODE v44 start site.
"Expressed genes" (check 3.7) are those expressed in any screen's control
cells, the same set the first audit used (scripts/audit_context.py).

Writes results/context_audit/compartments_recomputed_{agreement,coverage}.csv
and prints each check.

Usage:
    python scripts/check_compartments.py
"""

import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).parent))
from audit_context import CUT, gene_table  # noqa: E402
from compute_compartments import MATRICES, RES  # noqa: E402
from run_four_lines import screens  # noqa: E402

from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import load_pseudobulk  # noqa: E402

OUT = Path("results/context_audit")
USED = {}  # line -> the first matrix listed for it, the one used
for _acc, _line in MATRICES.items():
    USED.setdefault(_line, _acc)
SAME_LINE = [("ENCFF616PUW", "ENCFF080DPJ"), ("ENCFF754PFX", "ENCFF716LNI")]


def gene_values(path, genes):
    bins = pd.read_csv(path)
    lookup = pd.Series(
        bins.value.to_numpy(), index=pd.MultiIndex.from_frame(bins[["chrom", "start"]])
    )
    key = pd.MultiIndex.from_arrays([genes.chrom, (genes.tss // RES) * RES])
    return pd.Series(lookup.reindex(key).to_numpy(), index=genes.gene)


def spearman(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    return spearmanr(x[ok], y[ok])[0], int(ok.sum())


def main():
    data = load_config().paths.data_dir
    genes = gene_table(data / "raw" / "gencode" / "gencode.v44.basic.annotation.gtf.gz")
    vals = {
        acc: gene_values(data / "processed" / "compartments" / f"{acc}.csv", genes)
        for acc in MATRICES
    }

    s = pd.read_csv(OUT / "compartments_recomputed.csv")
    s["dropped"] = s.get("dropped", False).fillna(False).astype(bool)
    print("3.4 chromosomes dropped (|Spearman| with gene density < 0.3):")
    for acc, g in s.groupby("accession", sort=False):
        d = g[g.dropped]
        lst = ", ".join(f"{c} ({r:+.2f})" for c, r in zip(d.chrom, d.rho, strict=True)) or "none"
        print(f"  {MATRICES[acc]:6s} {acc}: {lst}; norm {','.join(sorted(set(g.norm)))}")
    print(f"  component kept: {s.component.value_counts().sort_index().to_dict()}")

    rows = []
    for a, b in SAME_LINE:
        rho, n = spearman(vals[a], vals[b])
        rows.append(
            {
                "check": "3.5",
                "a": f"{MATRICES[a]} {a}",
                "b": f"{MATRICES[b]} {b}",
                "spearman": rho,
                "genes": n,
                "pass": rho >= 0.8,
            }
        )
    for (l1, a), (l2, b) in combinations(USED.items(), 2):
        rho, n = spearman(vals[a], vals[b])
        rows.append(
            {
                "check": "3.6",
                "a": f"{l1} {a}",
                "b": f"{l2} {b}",
                "spearman": rho,
                "genes": n,
                "pass": 0.4 <= rho <= 0.95,
            }
        )
    agree = pd.DataFrame(rows)
    agree.to_csv(OUT / "compartments_recomputed_agreement.csv", index=False)
    print("\n3.5 same line (at least 0.8) and 3.6 between lines (0.4 to 0.95):")
    print(agree.round(3).to_string(index=False))

    expressed = set()
    for line, p in screens(data).items():
        b = load_pseudobulk(p, line)
        m = b.log_expr[b.is_control].mean(axis=0)
        expressed |= set(np.asarray(b.genes)[m > CUT])
    expressed = sorted(expressed)
    cov = pd.DataFrame(
        [
            {
                "line": MATRICES[acc],
                "accession": acc,
                "coverage": float(np.isfinite(vals[acc].reindex(expressed)).mean()),
            }
            for acc in MATRICES
        ]
    )
    cov.to_csv(OUT / "compartments_recomputed_coverage.csv", index=False)
    print(f"\n3.7 coverage of {len(expressed)} expressed genes (at least 90%):")
    print(cov.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
