"""Build HCT116 pseudobulk from the kept raw files, keeping every cell and gene.

Rule 7 of docs/qc-rules.md under Amendment 1: per guide pair, the mean raw
UMI per cell, in Replogle's `raw_bulk` layout, for all 38,606 genes and all
guide pairs. Cells are split by the marks of scripts/qc_hct116_cells.py
into three groups, each summed separately:

  * kept: pass rules 3 and 4 and, as the doublet test made it primary, the
    UMI ceiling (the primary set);
  * set aside by the ceiling only: pass rules 3 and 4, above the ceiling;
  * set aside by rule 3 or 4: below the UMI floor or at/above 16%
    mitochondrial.

Kept is the primary profile. Kept plus ceiling-only is sensitivity analysis
S3 (no ceiling); all three together are the unfiltered profile. Nothing is
dropped: a target whose symbol has no single Ensembl id is still summed,
labelled `{symbol}_{pair}_NA`, and where one start site has two guide pairs
(guides 1-2 and 3-4), each gets its own profile, tagged e.g. P1P2g12 and
P1P2g34.

Rows: `{symbol}_{pair}_{ENSG}` per targeting guide pair and
`control_{guide_target}` per non-targeting guide pair (core_control True).
var: Ensembl id (version removed), gene name, GENCODE v44 gene type.

Writes <data_dir>/interim/orion2025_hct116/pseudobulk/hct116_{kept,
setaside_ceiling,setaside_floor_mito}_raw_bulk.h5ad.

Usage:
    python scripts/pseudobulk_hct116.py [--limit N]   # N files, for testing
"""

import gzip
import json
import re
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).parent))
from qc_hct116_cells import CONTROL, pair_of  # noqa: E402

from pertctx.config import load_config  # noqa: E402

BLOCK = 1000  # profile rows added to the dense sums at a time
EXACT = 2**24  # float32 holds every integer below this exactly


def gene_types(gtf):
    out = {}
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 9)
            if f[2] == "gene":
                gid = re.search(r'gene_id "([^".]+)', f[8]).group(1)
                out[gid] = re.search(r'gene_type "([^"]+)', f[8]).group(1)
    return out


def add_dense(sums, r):
    """sums += r (sparse, same shape), a block of rows at a time."""
    nz = np.flatnonzero(np.diff(r.indptr))
    for i in range(0, len(nz), BLOCK):
        rows = nz[i : i + BLOCK]
        sums[rows] += r[rows].toarray()


def main():
    data = load_config().paths.data_dir
    raw = data / "raw" / "orion2025_hct116"
    qc = data / "interim" / "orion2025_hct116" / "qc"
    out = data / "interim" / "orion2025_hct116" / "pseudobulk"
    out.mkdir(parents=True, exist_ok=True)
    limit = int(sys.argv[sys.argv.index("--limit") + 1]) if "--limit" in sys.argv else None

    if json.loads((qc / "doublet_test.json").read_text())["ceiling"] != "primary":
        raise SystemExit("this script assumes the ceiling is primary: stop (docs/qc-rules.md)")
    genes = pl.read_parquet(raw / "metadata" / "gene_metadata.parquet").sort("gene_token_id")
    n_genes = genes.height
    ens = np.array([e.split(".")[0] for e in genes["ensembl_id"].to_list()])
    names = np.array(genes["gene_name"].to_list())
    sym = pd.Series(ens, index=names)
    unique_sym = sym[~sym.index.duplicated(keep=False)].to_dict()

    cols = ["guide_target", "gene_target", "pass_r3_umi", "pass_r4_mito", "pass_r5_ceiling"]
    t = pl.read_parquet(qc / "cells.parquet", columns=cols)
    cells = pd.DataFrame({k: t[k].to_numpy() for k in cols})  # no pyarrow
    del t
    r34 = cells.pass_r3_umi.to_numpy() & cells.pass_r4_mito.to_numpy()
    ceil = cells.pass_r5_ceiling.to_numpy()
    group = np.where(r34 & ceil, 0, np.where(r34, 1, 2))  # kept, ceiling, floor/mito

    pairs = pd.Index(sorted(cells.guide_target.unique()))
    first = cells.drop_duplicates("guide_target").set_index("guide_target").gene_target
    is_ctrl = (first.reindex(pairs) == CONTROL).to_numpy()
    tags = pd.Series(
        [None if c else f"{first[gt]}|{pair_of(gt)}" for gt, c in zip(pairs, is_ctrl, strict=True)]
    )
    shared = tags.duplicated(keep=False) & tags.notna()
    labels = []
    for gt, ctrl, twin in zip(pairs, is_ctrl, shared, strict=True):
        if ctrl:
            labels.append(f"control_{gt}")
        else:
            s, tag = first[gt], pair_of(gt)
            if twin:  # a second guide pair for the same start site, e.g. guides 3 and 4
                tag += "g" + "".join(g.rsplit("-", 1)[1] for g in gt.split("|"))
            labels.append(f"{s}_{tag}_{unique_sym.get(s, 'NA')}")
    print(f"genes with two guide pairs for one start site: {shared.sum() // 2}")
    if len(set(labels)) != len(labels):
        raise SystemExit("two guide pairs share a profile label: stop")
    prof = pairs.get_indexer(cells.guide_target)
    n_prof = len(pairs)
    print(f"{len(cells):,} cells, {n_prof:,} guide pairs ({is_ctrl.sum()} non-targeting)")

    files = sorted(
        (raw / "data").glob("HCT116_*.parquet"), key=lambda p: int(p.stem.split("Batch")[1])
    )
    kept = np.zeros((n_prof, n_genes), np.float32)
    ceiling = np.zeros((n_prof, n_genes), np.float32)
    floor = sp.csr_matrix((n_prof, n_genes), dtype=np.float64)
    counts = np.zeros((3, n_prof))
    offset = 0
    for k, f in enumerate(files[:limit] if limit else files, 1):
        t0 = time.time()
        df = pl.read_parquet(f, columns=["gene_token_id", "gene_expression"])
        n = df.height
        tok = df["gene_token_id"].explode().to_numpy().astype(np.int32)
        val = df["gene_expression"].explode().to_numpy().astype(np.float32)
        indptr = np.concatenate([[0], np.cumsum(df["gene_token_id"].list.len().to_numpy())])
        del df
        x = sp.csr_matrix((val, tok, indptr), shape=(n, n_genes))
        p, g = prof[offset : offset + n], group[offset : offset + n]
        for layer, target in ((0, kept), (1, ceiling), (2, None)):
            sel = np.flatnonzero(g == layer)
            if not len(sel):
                continue
            ind = sp.csr_matrix(
                (np.ones(len(sel), np.float32), (p[sel], np.arange(len(sel)))),
                shape=(n_prof, len(sel)),
            )
            r = (ind @ x[sel]).tocsr()
            if target is None:
                floor = floor + r.astype(np.float64)
            else:
                add_dense(target, r)
            counts[layer] += np.bincount(p[sel], minlength=n_prof)
        offset += n
        print(f"{f.stem}: {n:,} cells, {time.time() - t0:.1f} s ({k}/{len(files)})", flush=True)
    if limit is None and offset != len(cells):
        raise SystemExit("cells read differ from the cell table: stop")
    big = max(kept.max(), ceiling.max())
    if big >= EXACT:
        raise SystemExit(f"a sum reached {big:.0f}, beyond float32's exact range: stop")

    gt = gene_types(data / "raw" / "gencode" / "gencode.v44.basic.annotation.gtf.gz")
    var = pd.DataFrame(
        {"gene_name": names, "gene_type": [gt.get(e, "not_in_gencode_v44_basic") for e in ens]},
        index=ens,
    )
    suffix = f"_first{limit}" if limit else ""
    for name, s, c in (
        ("kept", kept, counts[0]),
        ("setaside_ceiling", ceiling, counts[1]),
        ("setaside_floor_mito", floor, counts[2]),
    ):
        with np.errstate(invalid="ignore", divide="ignore"):
            if sp.issparse(s):
                x = sp.diags(np.where(c > 0, 1 / np.maximum(c, 1), 0)) @ s
                x = x.astype(np.float32).tocsr()
            else:
                s /= np.maximum(c, 1)[:, None].astype(np.float32)  # in place; empty rows stay 0
                x = s
        a = ad.AnnData(
            X=x,
            obs=pd.DataFrame(
                {"core_control": is_ctrl, "num_cells_filtered": c, "guide_target": pairs},
                index=labels,
            ),
            var=var,
        )
        path = out / f"hct116_{name}_raw_bulk{suffix}.h5ad"
        a.write_h5ad(path, compression="gzip")
        print(f"{path.name}: {int(c.sum()):,} cells, {int((c > 0).sum()):,} profiles", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
