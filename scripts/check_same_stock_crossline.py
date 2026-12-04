"""Exploratory follow-up: does K562's CRISPRi gamma predict other lines too?

Reading rule in docs/predictions-same-stock.md ("Second follow-up"), written
before this was run. Partial Spearman of each line's response size with
Horlbeck 2016 K562 gamma, controlling for the DepMap all-line average.

Usage:
    python scripts/check_same_stock_crossline.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from check_depmap_profiles import response_size  # noqa: E402
from check_same_stock import N_BOOT, interval, load_gamma  # noqa: E402
from run_four_lines import screens  # noqa: E402

from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import load_pseudobulk  # noqa: E402
from pertctx.essentiality import ensembl_to_entrez, essentiality, load_gene_effect  # noqa: E402
from pertctx.partial import boot_partial, partial_spearman  # noqa: E402
from pertctx.programs import symbol_to_ensembl  # noqa: E402
from pertctx.qc import clean  # noqa: E402


def p_growth():
    """The main result, as check_same_stock.py wrote it."""
    d = pd.read_csv(Path("results/four_lines") / "same_stock.csv").set_index("stat")
    return float(d.loc["P_growth", "value"])


def main():
    data = load_config().paths.data_dir
    dm = data / "raw" / "depmap_24q4"
    ge = load_gene_effect(dm / "CRISPRGeneEffect.csv")
    e2z = ensembl_to_entrez(dm / "Gene.csv")
    s2e = symbol_to_ensembl(dm / "Gene.csv")
    by_ens = {s2e[s]: v for s, v in load_gamma(data).items() if s in s2e}
    pg = p_growth()
    rows = []
    for line, path in screens(data).items():
        targets, size = response_size(clean(load_pseudobulk(path, line)))
        pan = essentiality(targets, ge, e2z)
        gam = np.array([by_ens.get(t, np.nan) for t in targets])
        ok = np.isfinite(size) & np.isfinite(gam) & np.isfinite(pan)
        b = boot_partial(size[ok], [gam[ok]], pan[ok], N_BOOT, seed=0)[:, 0]
        value = partial_spearman(size[ok], gam[ok], pan[ok])
        lo, hi = interval(b)
        if line == "K562":
            reading = "(the main test)"
        elif value > pg / 4:
            reading = "K562-specific"
        elif value <= pg / 2:
            reading = "largely general"
        else:
            reading = "mixed"
        rows.append(
            {
                "line": line,
                "n": int(ok.sum()),
                "value": value,
                "lo": lo,
                "hi": hi,
                "reading": reading,
            }
        )
    df = pd.DataFrame(rows)
    df.to_csv(Path("results/four_lines") / "same_stock_crossline.csv", index=False)
    print(df.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
