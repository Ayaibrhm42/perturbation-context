"""What each HCT116 cleaning rule marks, overall, per batch and per perturbation.

Reads <data_dir>/interim/orion2025_hct116/qc/cells.parquet and
doublet_test.json (scripts/qc_hct116_cells.py). The primary set is rules 3
and 4, plus the UMI ceiling if the doublet test made it primary
(docs/qc-rules.md, rule 5). Nothing is removed; this only counts.

Per perturbation (guide pair), the share set aside by the primary rules is
compared across perturbations; those more than 5 raw MADs above the median
share are listed (Amendment 1).

Then, read without a rule written in advance (exploratory): which rule sets
the outliers' cells aside, and whether the share set aside follows how
essential the target is in HCT116 (DepMap 24Q4 Chronos, Spearman; essential
meaning Chronos below -0.5).

Writes results/context_audit/hct116_qc_{rules,batches,perturbations}.csv.

Usage:
    python scripts/report_hct116_qc.py
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import polars as pl

from pertctx.config import load_config
from pertctx.essentiality import (
    ensembl_to_entrez,
    essentiality,
    line_models,
    load_gene_effect,
)

OUT = Path("results/context_audit")
MAD_LIMIT = 5
CONTROL = "Non-Targeting"
RULES = [
    "pass_r3_umi",
    "pass_r4_mito",
    "pass_r5_ceiling",
    "pass_s1_osca",
    "pass_s2_best_practices",
    "pass_s4_batches",
]


def main():
    qc = load_config().paths.data_dir / "interim" / "orion2025_hct116" / "qc"
    dt = json.loads((qc / "doublet_test.json").read_text())
    cols = ["sample", "guide_target", "gene_target", *RULES]
    t = pl.read_parquet(qc / "cells.parquet", columns=cols)
    c = pd.DataFrame({k: t[k].to_numpy() for k in cols})  # no pyarrow
    primary = c["pass_r3_umi"] & c["pass_r4_mito"]
    if dt["ceiling"] == "primary":
        primary &= c["pass_r5_ceiling"]
    c["pass_primary"] = primary
    OUT.mkdir(parents=True, exist_ok=True)

    rows = [
        {"rule": r, "cells_marked": int((~c[r]).sum()), "share_marked": float((~c[r]).mean())}
        for r in [*RULES, "pass_primary"]
    ]
    rules = pd.DataFrame(rows)
    rules.to_csv(OUT / "hct116_qc_rules.csv", index=False)
    print(f"doublet test: ceiling {dt['ceiling']}\n")
    print(rules.to_string(index=False, float_format=lambda v: f"{v:.4f}"))

    batch = c.groupby("sample")["pass_primary"].agg(cells="size", kept="sum")
    batch["share_set_aside"] = 1 - batch.kept / batch.cells
    batch.to_csv(OUT / "hct116_qc_batches.csv")
    print(
        "\nset aside per batch: median "
        f"{batch.share_set_aside.median():.3f}, range "
        f"{batch.share_set_aside.min():.3f} to {batch.share_set_aside.max():.3f}"
    )

    pert = c.groupby(["gene_target", "guide_target"])["pass_primary"].agg(cells="size", kept="sum")
    pert["share_set_aside"] = 1 - pert.kept / pert.cells
    pert = pert.reset_index()
    pert["is_control"] = pert.gene_target == CONTROL
    tested = pert[~pert.is_control & (pert.cells >= 25)]
    med = tested.share_set_aside.median()
    mad = (tested.share_set_aside - med).abs().median()
    pert["outlier"] = (
        ~pert.is_control & (pert.cells >= 25) & (pert.share_set_aside > med + MAD_LIMIT * mad)
    )
    pert["fewer_than_25_kept"] = pert.kept < 25
    pert.sort_values("share_set_aside", ascending=False).to_csv(
        OUT / "hct116_qc_perturbations.csv", index=False
    )
    nt = pert[pert.is_control]
    print(
        f"\nperturbations (guide pairs, >= 25 cells): {len(tested):,}; "
        f"median share set aside {med:.3f} (MAD {mad:.3f})"
    )
    print(
        f"non-targeting guide pairs: {len(nt)}, median share set aside "
        f"{nt.share_set_aside.median():.3f}"
    )
    out = pert[pert.outlier].sort_values("share_set_aside", ascending=False)
    print(f"outliers (> {MAD_LIMIT} MADs above the median): {len(out)}")
    print(out.head(25).to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    lost = pert[~pert.is_control & (pert.cells >= 25) & pert.fewer_than_25_kept]
    print(f"\nperturbations with >= 25 cells before, < 25 kept: {len(lost)}")

    print("\nExploratory: which rule marks the cells, outliers vs all perturbations")
    per = c.assign(**{r: ~c[r] for r in RULES[:3]}).groupby("guide_target")[RULES[:3]].mean()
    for name, sel in (("outliers", pert.outlier), ("all tested", pert.cells >= 25)):
        g = pert.loc[sel & ~pert.is_control, "guide_target"]
        print(f"  {name:10s}", "  ".join(f"{r} {per.loc[g, r].median():.3f}" for r in RULES[:3]))

    dm = load_config().paths.data_dir / "raw" / "depmap_24q4"
    ge = load_gene_effect(dm / "CRISPRGeneEffect.csv")
    e2z = ensembl_to_entrez(dm / "Gene.csv")
    raw = load_config().paths.data_dir / "raw" / "orion2025_hct116"
    g = pl.read_parquet(raw / "metadata" / "gene_metadata.parquet")
    sym = pd.Series(g["ensembl_id"].to_numpy(), index=g["gene_name"].to_numpy())
    sym = sym[~sym.index.duplicated(keep=False)].str.split(".").str[0]
    t = pert[~pert.is_control & (pert.cells >= 25)].copy()
    t["chronos_hct116"] = essentiality(
        t.gene_target.map(sym).to_numpy(), ge, e2z, line_models(dm / "Model.csv", ge, "HCT116")
    )
    t = t[np.isfinite(t.chronos_hct116)]
    rho = t[["share_set_aside", "chronos_hct116"]].corr(method="spearman").iloc[0, 1]
    ess = t.chronos_hct116 < -0.5
    print(f"  perturbations with a DepMap HCT116 score: {len(t):,}")
    print(f"  Spearman(share set aside, Chronos): {rho:+.3f}")
    print(
        f"  essential among outliers {ess[t.outlier].mean():.1%} "
        f"({ess[t.outlier].sum()} of {t.outlier.sum()}), among all {ess.mean():.1%}"
    )
    print(
        f"  median share set aside: essential {t.share_set_aside[ess].median():.3f}, "
        f"other {t.share_set_aside[~ess].median():.3f}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
