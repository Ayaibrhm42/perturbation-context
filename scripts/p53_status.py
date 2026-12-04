"""Does each screen's cell line have a working p53 response?

Read from DepMap CRISPR scores rather than from annotation, because a line can
carry wild-type TP53 and still have the pathway disabled. In a line where p53
works it holds growth back, so:

  * knocking out TP53 makes cells grow faster (positive Chronos), and
  * knocking out MDM2, which keeps p53 switched off, is lethal (strongly
    negative), as are PPM1D and USP7 to a lesser degree.

In a line without working p53 none of these matter, and all sit near zero.

Usage:
    python scripts/p53_status.py
"""

import sys

import numpy as np
import pandas as pd

from pertctx.config import load_config
from pertctx.essentiality import line_models, load_gene_effect

LINES = ["K562", "RPE1", "HEPG2", "JURKAT"]
GENES = ["TP53", "MDM2", "PPM1D", "USP7", "CDKN1A"]


def main():
    d = load_config().paths.data_dir / "raw" / "depmap_24q4"
    ge = load_gene_effect(d / "CRISPRGeneEffect.csv")
    g = pd.read_csv(d / "Gene.csv", usecols=["symbol", "entrez_id"]).dropna()
    entrez = {s: int(e) for s, e in zip(g.symbol, g.entrez_id, strict=True)}

    print("Chronos gene effect: 0 = no effect, -1 = typical essential gene, >0 = faster growth")
    print(f"{'line':8s} " + " ".join(f"{x:>7s}" for x in GENES) + "  screens")
    for line in LINES:
        models = line_models(d / "Model.csv", ge, line)
        vals = [ge.loc[models, entrez[x]].mean() for x in GENES]
        print(f"{line:8s} " + " ".join(f"{v:+7.2f}" for v in vals) + f"  {len(models)}")

    for x in ("TP53", "MDM2"):
        q = np.nanpercentile(ge[entrez[x]], [10, 50, 90])
        print(f"all {len(ge)} lines, {x}: 10th {q[0]:+.2f}, median {q[1]:+.2f}, 90th {q[2]:+.2f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
