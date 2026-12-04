"""Error bars for the DepMap profile check.

Bootstraps perturbations (2,000 resamples, seed 0) to give 95% intervals for
each line's Spearman(response size, line Chronos - all-line Chronos), and for
RPE1's value minus each other line's (paired on the shared genes). Run
twice: on each line's own screen, and on only the genes screened in all
four lines, so that differences cannot come from which genes each screen
happened to include.

Usage:
    python scripts/check_profile_uncertainty.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).parent))
from check_depmap_profiles import response_size  # noqa: E402
from run_four_lines import screens  # noqa: E402

from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import load_pseudobulk  # noqa: E402
from pertctx.essentiality import (  # noqa: E402
    ensembl_to_entrez,
    essentiality,
    line_models,
    load_gene_effect,
)
from pertctx.qc import clean  # noqa: E402

N_BOOT = 2000


def spearman(a, b):
    ra, rb = rankdata(a), rankdata(b)
    return float(np.corrcoef(ra, rb)[0, 1])


def boot(size, resid, rng):
    n = len(size)
    out = np.empty(N_BOOT)
    for i in range(N_BOOT):
        idx = rng.integers(0, n, n)
        out[i] = spearman(size[idx], resid[idx])
    return out


def main():
    data = load_config().paths.data_dir
    dm = data / "raw" / "depmap_24q4"
    ge = load_gene_effect(dm / "CRISPRGeneEffect.csv")
    e2z = ensembl_to_entrez(dm / "Gene.csv")
    per_line = {}
    for line, path in screens(data).items():
        bulk = clean(load_pseudobulk(path, line))
        pert = ~bulk.is_control
        print(
            f"{line}: median cells per perturbation profile {np.nanmedian(bulk.n_cells[pert]):.0f}"
        )
        targets, size = response_size(bulk)
        pan = essentiality(targets, ge, e2z)
        own = essentiality(targets, ge, e2z, line_models(dm / "Model.csv", ge, line))
        resid = own - pan
        ok = np.isfinite(size) & np.isfinite(resid)
        per_line[line] = dict(
            zip(np.asarray(targets)[ok], zip(size[ok], resid[ok], strict=True), strict=True)
        )

    shared = set.intersection(*(set(d) for d in per_line.values()))
    out = []
    for label, genes in (("own screen", None), (f"{len(shared)} genes in all four", shared)):
        print(f"\n=== {label}")
        dist = {}
        for line, d in per_line.items():
            keys = sorted(d) if genes is None else sorted(genes)
            size = np.array([d[k][0] for k in keys])
            resid = np.array([d[k][1] for k in keys])
            # Same seed for every line: on the shared genes the resamples are
            # then paired, so the differences below are paired too.
            dist[line] = boot(size, resid, np.random.default_rng(0))
            lo, hi = np.percentile(dist[line], [2.5, 97.5])
            rho = spearman(size, resid)
            print(f"  {line:7s} n={len(keys):5d}  rho {rho:+.3f}  95% [{lo:+.3f}, {hi:+.3f}]")
            out.append(
                {"genes": label, "line": line, "n": len(keys), "rho": rho, "lo": lo, "hi": hi}
            )
        for other in ("HepG2", "K562", "Jurkat"):
            diff = dist["RPE1"] - dist[other]
            lo, hi = np.percentile(diff, [2.5, 97.5])
            print(f"  RPE1 - {other:6s} {np.mean(diff):+.3f}  95% [{lo:+.3f}, {hi:+.3f}]")
    pd.DataFrame(out).to_csv(Path("results/four_lines") / "profile_uncertainty.csv", index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
