"""One depth scale for every line (rule 8 of docs/qc-rules.md).

Deltas are log(1 + perturbed) - log(1 + control) on mean UMI per cell. The
pseudocount of 1 shrinks a fold change more where counts are low, so a line
sequenced less deeply shows the same biology as a smaller response. Each
line's profiles are therefore multiplied by one factor, chosen so that its
mean control profile, summed over the genes every line measures, equals
K562's. Then every line meets the pseudocount at the same depth.

The factors are computed by scripts/make_depth_factors.py and stored in
<data_dir>/processed/depth_factors.csv. `load_pseudobulk` applies them.
Setting the environment variable PERTCTX_RULER=raw switches them off, which
reproduces the results made before 7 December 2026.
"""

import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from pertctx.config import load_config

REFERENCE = "K562"
TABLE = Path("processed") / "depth_factors.csv"


def _ensembl(ids):
    return np.array([str(g).split(".")[0] for g in ids])


def compute_factors(paths):
    """paths: line name -> pseudobulk .h5ad. Returns one row per line."""
    data = {}
    for line, path in paths.items():
        a = ad.read_h5ad(path)
        ctrl = np.asarray(a.X[a.obs["core_control"].to_numpy().astype(bool)], float)
        data[line] = (Path(path).name, pd.Series(ctrl.mean(axis=0), index=_ensembl(a.var.index)))
    shared = sorted(set.intersection(*[set(s.index) for _, s in data.values()]))
    totals = {line: float(s[shared].sum()) for line, (_, s) in data.items()}
    return pd.DataFrame(
        [
            {
                "line": line,
                "file": fname,
                "shared_genes": len(shared),
                "control_total": totals[line],
                "factor": totals[REFERENCE] / totals[line],
            }
            for line, (fname, _) in data.items()
        ]
    )


def factor_for(path):
    """The depth factor for one pseudobulk file, or 1 if PERTCTX_RULER=raw."""
    mode = os.environ.get("PERTCTX_RULER", "common")
    if mode == "raw":
        return 1.0
    if mode != "common":
        raise ValueError(f"PERTCTX_RULER must be 'common' or 'raw', not {mode!r}")
    table = load_config().paths.data_dir / TABLE
    if not table.exists():
        raise RuntimeError(f"{table} is missing: run scripts/make_depth_factors.py")
    t = pd.read_csv(table)
    hit = t[t.file == Path(path).name]
    if len(hit) != 1:
        raise RuntimeError(f"no depth factor for {Path(path).name} in {table}")
    return float(hit.factor.iloc[0])
