"""How unusual, and how relevant, is each line's own DepMap essentiality?

Exploratory; the reading rule is in docs/four-line-results.md, written before
this was run. For each line, on its own screen:

  residual  = line Chronos - mean Chronos over all DepMap lines
  spread    = standard deviation of the residual across screened genes
  relevance = Spearman(residual, response size), where response size is the
              mean squared delta over expressed genes (own target excluded)
              minus the noise expected for that many cells

Usage:
    python scripts/check_depmap_profiles.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).parent))
from run_four_lines import screens  # noqa: E402
from run_programs import CUT, one_row_per_target  # noqa: E402

from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import load_pseudobulk  # noqa: E402
from pertctx.essentiality import (  # noqa: E402
    ensembl_to_entrez,
    essentiality,
    line_models,
    load_gene_effect,
)
from pertctx.programs import own_target_masked  # noqa: E402
from pertctx.qc import clean  # noqa: E402


def response_size(bulk):
    """Targets, and noise-corrected mean squared delta for each."""
    ctrl = bulk.log_expr[bulk.is_control]
    base = ctrl.mean(axis=0)
    expressed = base > CUT
    noise = ((ctrl[:, expressed] - base[expressed]) ** 2).sum() / (
        (ctrl.shape[0] - 1) * expressed.sum()
    )
    ctrl_cells = np.median(bulk.n_cells[bulk.is_control])
    r = one_row_per_target(bulk)
    targets = bulk.targets[r]
    delta = own_target_masked(bulk.log_expr[r] - base, targets, bulk.genes)[:, expressed]
    size = np.nanmean(delta**2, axis=1) - noise * ctrl_cells / bulk.n_cells[r]
    return targets, size


def describe(label, line, pan, size):
    resid = line - pan
    ok = np.isfinite(resid) & np.isfinite(size)
    return {
        "line": label,
        "genes": int(ok.sum()),
        "sd_residual": float(np.std(resid[ok])),
        "r_line_vs_all": float(np.corrcoef(line[ok], pan[ok])[0, 1]),
        "rho_size_all": float(spearmanr(size[ok], pan[ok])[0]),
        "rho_size_line": float(spearmanr(size[ok], line[ok])[0]),
        "rho_size_residual": float(spearmanr(size[ok], resid[ok])[0]),
    }


def main():
    data = load_config().paths.data_dir
    dm = data / "raw" / "depmap_24q4"
    ge = load_gene_effect(dm / "CRISPRGeneEffect.csv")
    e2z = ensembl_to_entrez(dm / "Gene.csv")
    names = pd.read_csv(dm / "Model.csv").set_index("ModelID").CellLineName
    rows = []
    for line, path in screens(data).items():
        targets, size = response_size(clean(load_pseudobulk(path, line)))
        pan = essentiality(targets, ge, e2z)
        models = line_models(dm / "Model.csv", ge, line)
        rows.append(describe(line, essentiality(targets, ge, e2z, models), pan, size))
        if len(models) > 1:
            for m in models:
                one = essentiality(targets, ge, e2z, [m])
                rows.append(describe(f"  {names[m]}", one, pan, size))
    df = pd.DataFrame(rows)
    df.to_csv(Path("results/four_lines") / "depmap_profiles.csv", index=False)
    print(df.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
