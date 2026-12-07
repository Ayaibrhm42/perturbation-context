"""Compute each line's depth factor (rule 8 of docs/qc-rules.md, pertctx.depth).

The shared genes are those all five lines measure, so the factors do not
change when HCT116 joins an analysis. HCT116's own factor is recomputed when
its pseudobulk is rebuilt after cell filtering.

Writes <data_dir>/processed/depth_factors.csv.

Usage:
    python scripts/make_depth_factors.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from run_four_lines import screens  # noqa: E402

from pertctx.config import load_config  # noqa: E402
from pertctx.depth import TABLE, compute_factors  # noqa: E402


def main():
    data = load_config().paths.data_dir
    paths = dict(screens(data))
    paths["HCT116"] = data / "interim" / "orion2025_hct116" / "hct116_raw_bulk.h5ad"
    t = compute_factors(paths)
    (data / TABLE).parent.mkdir(parents=True, exist_ok=True)
    t.to_csv(data / TABLE, index=False)
    print(t.round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
