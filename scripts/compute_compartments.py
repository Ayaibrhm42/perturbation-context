"""Recompute A/B compartments the same way for every line (Amendment 1 of
docs/data-quality.md), from ENCODE contact matrices read over the network.

Each chromosome's 500 kb intra-chromosomal matrix is cached under
<data_dir>/interim/compartments/matrices/, so a rerun reads nothing again.
Per-bin values go to <data_dir>/processed/compartments/<accession>.csv and a
per-chromosome summary to results/context_audit/compartments_recomputed.csv.

Usage:
    python scripts/compute_compartments.py
"""

import gzip
import json
import sys
import urllib.request
from pathlib import Path

import hicstraw
import numpy as np
import pandas as pd
import pyBigWig
from scipy.stats import spearmanr

from pertctx.config import load_config

RES = 500_000
MATRICES = {  # accession -> line; the first per line is the one used
    "ENCFF616PUW": "K562",
    "ENCFF274QIY": "RPE1",
    "ENCFF807IRK": "HepG2",
    "ENCFF754PFX": "Jurkat",
    "ENCFF750AOC": "HCT116",
    "ENCFF080DPJ": "K562",  # check 3.5: older pipeline, same experiment
    "ENCFF716LNI": "Jurkat",  # check 3.5: the other experiment
}
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
MIN_COVERAGE = 0.1
MIN_RHO = 0.3


def encode_url(acc):
    req = urllib.request.Request(
        f"https://www.encodeproject.org/files/{acc}/?format=json",
        headers={"Accept": "application/json"},
    )
    return json.loads(urllib.request.urlopen(req, timeout=60).read())["cloud_metadata"]["url"]


def gene_starts(gtf):
    rows = []
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if f[2] == "gene":
                gid = f[8].split('gene_id "', 1)[1].split('"', 1)[0].split(".")[0]
                rows.append((gid, f[0], int(f[3]) if f[6] == "+" else int(f[4])))
    return pd.DataFrame(rows, columns=["gene", "chrom", "tss"]).drop_duplicates("gene")


def read_matrix(hic, chrom, length, cache):
    if cache.exists():
        z = np.load(cache)
        return z["m"], str(z["norm"])
    for norm in ("SCALE", "VC_SQRT"):
        try:
            zd = hic.getMatrixZoomData(chrom, chrom, "observed", norm, "BP", RES)
            m = zd.getRecordsAsMatrix(0, length - 1, 0, length - 1)
        except Exception:  # noqa: BLE001 (hicstraw raises plain exceptions)
            continue
        if m.size > 1 and np.isfinite(m).any() and np.nansum(m) > 0:
            np.savez(cache, m=m, norm=norm)
            return m, norm
    raise RuntimeError(f"{chrom}: no SCALE or VC_SQRT matrix at {RES}")


def eigen(m, density):
    """Steps 2-6 of the method. Returns per-bin value (NaN = removed), and info."""
    m = np.nan_to_num(np.asarray(m, float))
    lower, upper = np.tril(m, -1), np.triu(m, 1)
    if not lower.any() and upper.any():  # only the upper triangle was returned
        m = m + upper.T
    elif not np.allclose(m, m.T):
        raise ValueError("matrix is neither symmetric nor upper-triangular")
    n = len(m)
    cov = m.sum(axis=1)
    ok = cov >= MIN_COVERAGE * np.median(cov[cov > 0])
    sub = m[np.ix_(ok, ok)]
    k = len(sub)
    oe = np.zeros_like(sub)
    for d in range(k):
        diag = np.diagonal(sub, d)
        mean = diag.mean()
        if mean > 0:
            idx = np.arange(k - d)
            oe[idx, idx + d] = diag / mean
            oe[idx + d, idx] = diag / mean
    corr = np.corrcoef(oe)
    corr = np.nan_to_num(corr)
    corr -= corr.mean(axis=1, keepdims=True)
    vals, vecs = np.linalg.eigh(corr)
    top = vecs[:, np.argsort(vals)[::-1][:3]]
    dens = density[:n][ok]
    rhos = [spearmanr(top[:, j], dens)[0] for j in range(3)]
    j = int(np.nanargmax(np.abs(rhos)))
    out = np.full(n, np.nan)
    info = {"bins": n, "bins_kept": int(ok.sum()), "component": j + 1, "rho": float(rhos[j])}
    if abs(rhos[j]) >= MIN_RHO:
        out[ok] = np.sign(rhos[j]) * top[:, j]
    else:
        info["dropped"] = True
    return out, info


def main():
    data = load_config().paths.data_dir
    cache_dir = data / "interim" / "compartments" / "matrices"
    out_dir = data / "processed" / "compartments"
    cache_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    genes = gene_starts(data / "raw" / "gencode" / "gencode.v44.basic.annotation.gtf.gz")
    # GRCh38 chromosome lengths from an ENCODE GRCh38 file already verified by MD5.
    ref = pyBigWig.open(str(data / "raw" / "encode" / "compartments" / "ENCFF347IRJ.bigWig"))
    lengths = ref.chroms()

    summary = []
    for acc, line in MATRICES.items():
        hic = hicstraw.HiCFile(encode_url(acc))
        header = {c.name: c.length for c in hic.getChromosomes()}
        bad = [c for c in CHROMS if header.get(c) != lengths.get(c)]
        if hic.getGenomeID() != "hg38" or bad:
            raise SystemExit(f"{acc}: genome {hic.getGenomeID()}, length mismatch {bad}")
        rows = []
        for chrom in CHROMS:
            m, norm = read_matrix(hic, chrom, lengths[chrom], cache_dir / f"{acc}_{chrom}.npz")
            g = genes[genes.chrom == chrom].tss.to_numpy()
            density = np.bincount(g // RES, minlength=len(m))
            value, info = eigen(m, density)
            summary.append({"accession": acc, "line": line, "chrom": chrom, "norm": norm, **info})
            rows.append(
                pd.DataFrame({"chrom": chrom, "start": np.arange(len(m)) * RES, "value": value})
            )
            print(
                f"{acc} {line} {chrom}: PC{info['component']} rho {info['rho']:+.2f}"
                f"{' DROPPED' if info.get('dropped') else ''}",
                flush=True,
            )
        pd.concat(rows).to_csv(out_dir / f"{acc}.csv", index=False)
    s = pd.DataFrame(summary)
    Path("results/context_audit").mkdir(parents=True, exist_ok=True)
    s.to_csv("results/context_audit/compartments_recomputed.csv", index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
