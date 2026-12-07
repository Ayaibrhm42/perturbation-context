"""Section 1 of docs/data-quality.md: audit the HCT116 screen (X-Atlas/Orion)
and write its pseudobulk in Replogle's layout.

Reads what scripts/pseudobulk_orion.py kept (sums.npz, cells.parquet,
checks.json, gene_metadata.parquet). Choices fixed here, before the checks
were run:

  * the paper's full text could not be read (bioRxiv refuses automated
    access; Europe PMC has the abstract only), so check 1.3 and 1.9 compare
    with the dataset card on Hugging Face: a median of at least 140 cells per
    perturbation and a 75.4% median on-target knockdown in HCT116. The card
    gives no HCT116-only cell total, so the total is reported, not checked;
  * cells per perturbation (1.3) counts every cell per `gene_target`;
  * batch outliers (1.6, 1.10): a batch is listed if its value is more than
    5 median absolute deviations from the median over batches;
  * controls (1.7) are one profile per non-targeting guide pair, as for HepG2
    and Jurkat. Per-batch control sums are used only for check 1.10;
  * knockdown (1.9) is `pertctx.qc.remaining_fraction`, the project's rule;
  * agreement (1.11): for each pair of lines, both screens cleaned by the
    knockdown rule, targets with at least 100 cells in both (the project's
    `well_powered`), Pearson correlation of the two deltas over genes
    expressed in both, target gene masked; the median over targets is the
    pair's value.

Writes <data_dir>/interim/orion2025_hct116/hct116_raw_bulk.h5ad and
results/context_audit/hct116_*.csv.

Usage:
    python scripts/audit_hct116.py
"""

import gzip
import json
import sys
from itertools import combinations
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).parent))
from run_four_lines import screens  # noqa: E402

from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import align, load_pseudobulk  # noqa: E402
from pertctx.qc import clean, remaining_fraction  # noqa: E402

OUT = Path("results/context_audit")
CUT = np.log1p(0.5)
CARD_MEDIAN_CELLS = 140
CARD_KNOCKDOWN = 0.754
MAD_LIMIT = 5


def outliers(values):
    v = pd.Series(values)
    med = v.median()
    mad = (v - med).abs().median()
    return v[(v - med).abs() > MAD_LIMIT * mad] if mad > 0 else v.iloc[:0]


def gencode_ids(gtf):
    ids = set()
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if not line.startswith("#"):
                f = line.split("\t", 9)
                if f[2] == "gene":
                    ids.add(f[8].split('gene_id "', 1)[1].split('"', 1)[0].split(".")[0])
    return ids


def main():
    data = load_config().paths.data_dir
    d = data / "interim" / "orion2025_hct116"
    OUT.mkdir(parents=True, exist_ok=True)
    res = {}

    # 1.1, 1.2 from the stream's own record.
    chk = json.loads((d / "checks.json").read_text())
    res["1.1 files with matching SHA-256"] = f"{sum(v['sha256_ok'] for v in chk.values())} of 109"
    res["1.2 non-integer or negative counts"] = sum(
        v["non_integer_or_negative"] for v in chk.values()
    )
    res["1.2 gene tokens out of range"] = sum(v["token_out_of_range"] for v in chk.values())

    cells = pl.read_parquet(d / "cells.parquet")
    res["1.3 total cells (card gives no HCT116-only total)"] = cells.height
    per = cells.filter(pl.col("gene_target") != "Non-Targeting").group_by("gene_target").len()
    med = float(per["len"].median())
    res["1.3 perturbations"] = per.height
    res["1.3 median cells per perturbation"] = med
    res["1.3 pass (within 5% of >= 140)"] = med >= CARD_MEDIAN_CELLS * 0.95

    # 1.4 gene ids.
    genes = pl.read_parquet(d / "gene_metadata.parquet").sort("gene_token_id")
    ens = [e.split(".")[0] for e in genes["ensembl_id"].to_list()]
    gc = gencode_ids(data / "raw" / "gencode" / "gencode.v44.basic.annotation.gtf.gz")
    res["1.4 genes"] = len(ens)
    res["1.4 duplicated Ensembl ids"] = len(ens) - len(set(ens))
    res["1.4 share in GENCODE v44"] = float(np.mean([e in gc for e in ens]))

    res["1.5 cells failing pass_guide_filter"] = int((cells["pass_guide_filter"] != 1).sum())

    # 1.6 per-batch UMI and mitochondrial %.
    batch = (
        cells.group_by("sample")
        .agg(
            pl.len().alias("cells"),
            pl.col("total_counts").median().alias("median_umi"),
            pl.col("pct_counts_mt").median().alias("median_pct_mt"),
        )
        .sort("sample")
    )
    batch = pd.DataFrame(batch.to_dict(as_series=False)).set_index("sample")  # no pyarrow
    res["1.6 median UMI per cell (all cells)"] = float(cells["total_counts"].median())
    res["1.6 batches, UMI outliers"] = outliers(batch.median_umi).round(0).to_dict()
    res["1.6 batches, mito % outliers"] = outliers(batch.median_pct_mt).round(2).to_dict()
    batch.to_csv(OUT / "hct116_batches.csv")

    # Pseudobulk profiles.
    st = np.load(d / "sums.npz")
    labels = st["labels"].astype(str)
    sums, counts = st["sums"], st["counts"]
    is_guide = np.char.startswith(labels, "ctrlguide|")
    is_batch = np.char.startswith(labels, "ctrlbatch|")
    pert = ~is_guide & ~is_batch
    res["1.7 control guide-pair profiles"] = int(is_guide.sum())
    res["1.7 of which >= 50 cells"] = int((counts[is_guide] >= 50).sum())
    res["1.7 pass (>= 20)"] = int((counts[is_guide] >= 50).sum()) >= 20

    keep_cols = ~pd.Series(ens).duplicated(keep=False).to_numpy()
    rows = is_guide | pert
    names = [
        f"control_{lab.split('|', 1)[1]}" if g else lab
        for lab, g in zip(labels[rows], is_guide[rows], strict=True)
    ]
    means = sums[rows][:, keep_cols] / counts[rows][:, None]
    path = d / "hct116_raw_bulk.h5ad"
    ad.AnnData(
        X=means.astype(np.float32),
        obs=pd.DataFrame(
            {"core_control": is_guide[rows], "num_cells_filtered": counts[rows]},
            index=names,
        ),
        var=pd.DataFrame(index=np.array(ens)[keep_cols]),
    ).write_h5ad(path)
    hct = load_pseudobulk(path, "HCT116")

    # 1.8 targets present.
    others = {k: load_pseudobulk(p, k) for k, p in screens(data).items()}
    wanted = set().union(
        *[
            {t for t, c in zip(b.targets, b.is_control, strict=True) if t and not c}
            for b in others.values()
        ]
    )
    have = {t for t in hct.targets if t}
    res["1.8 four-line targets"] = len(wanted)
    res["1.8 with an HCT116 profile"] = len(wanted & have)
    res["1.8 shared by all five lines"] = len(
        set.intersection(*[{t for t in b.targets if t} for b in [*others.values(), hct]])
    )

    # 1.9 knockdown.
    rem = remaining_fraction(hct)
    ok = np.isfinite(rem)
    res["1.9 profiles with a measurable target"] = int(ok.sum())
    res["1.9 failed knockdowns (>= 50% remaining), dropped"] = int((rem[ok] >= 0.5).sum())
    res["1.9 median remaining fraction"] = float(np.median(rem[ok]))
    res["1.9 card's median remaining"] = round(1 - CARD_KNOCKDOWN, 3)
    res["1.9 pass (within 10 points)"] = abs(np.median(rem[ok]) - (1 - CARD_KNOCKDOWN)) <= 0.10

    # 1.10 per-batch control profile vs pooled control.
    ctrl = np.log1p(sums[is_batch][:, keep_cols] / counts[is_batch][:, None])
    pooled = np.log1p(sums[is_batch][:, keep_cols].sum(0) / counts[is_batch].sum())
    expr = pooled > CUT
    rho = pd.Series(
        [spearmanr(c[expr], pooled[expr])[0] for c in ctrl],
        index=[lab.split("|", 1)[1] for lab in labels[is_batch]],
    )
    batch["control_spearman"] = rho
    batch.to_csv(OUT / "hct116_batches.csv")
    res["1.10 control Spearman, min / median"] = (round(rho.min(), 4), round(rho.median(), 4))
    res["1.10 batches beyond 5 MAD"] = outliers(rho).round(4).to_dict()

    # 1.11 agreement with the other lines.
    lines = {**others, "HCT116": hct}
    cleaned = {k: clean(b) for k, b in lines.items()}
    pairs = []
    for a, b in combinations(lines, 2):
        al = align(cleaned[a], cleaned[b])
        sel = al.well_powered(100)
        e = al.expressed
        r = []
        for i in np.where(sel)[0]:
            m = e & al.target_gene_mask[i]
            r.append(np.corrcoef(al.delta_a[i, m], al.delta_b[i, m])[0, 1])
        pairs.append({"a": a, "b": b, "targets": len(r), "median_pearson": float(np.nanmedian(r))})
    pairs = pd.DataFrame(pairs)
    pairs.to_csv(OUT / "hct116_agreement.csv", index=False)
    old = pairs[(pairs.a != "HCT116") & (pairs.b != "HCT116")]
    new = pairs[(pairs.a == "HCT116") | (pairs.b == "HCT116")]
    res["1.11 lowest existing pair"] = round(old.median_pearson.min(), 3)
    res["1.11 HCT116 median over its pairs"] = round(new.median_pearson.median(), 3)
    res["1.11 pass"] = new.median_pearson.median() >= old.median_pearson.min()

    for k, v in res.items():
        print(f"{k}: {v}")
    print("\n1.11 per pair:")
    print(pairs.round(3).to_string(index=False))
    pd.Series({k: str(v) for k, v in res.items()}).to_csv(OUT / "hct116_checks.csv", header=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
