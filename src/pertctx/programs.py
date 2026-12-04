"""Do a gene program's genes respond in step with how essential the knocked-down gene is?

Used by Predictions 3 and 3b in docs/predictions-p53.md. Within one line, no
transfer: each perturbation gets a program score, the mean delta over the
program's expressed genes (its own target gene excluded). rho is the Spearman
correlation, across perturbations, between that score and the line's DepMap
Chronos score for the knocked-down gene. Essential knockdowns move many genes,
so rho is compared with the same correlation for random sets of expressed
genes of the same size:

    S = median(rho_random) - rho_program

Chronos is more negative for more essential genes, so S > 0 means the
program's genes rise with essentiality more than genes in general.
"""

import json

import numpy as np
import pandas as pd
from scipy.stats import rankdata

N_RANDOM = 1000


def load_gene_set(path):
    """(name, list of symbols) from an MSigDB JSON file holding one set."""
    with open(path) as f:
        ((name, body),) = json.load(f).items()
    return name, list(body["geneSymbols"])


def symbol_to_ensembl(gene_csv):
    """HGNC symbol -> Ensembl id from DepMap's Gene.csv.

    Approved symbols first; a previous symbol is used only if it is not some
    other gene's approved symbol, and only if it names a single gene.
    """
    g = pd.read_csv(gene_csv, usecols=["symbol", "prev_symbol", "ensembl_gene_id"])
    g = g.dropna(subset=["ensembl_gene_id"])
    out = dict(zip(g.symbol, g.ensembl_gene_id, strict=True))
    prev = {}
    for e, ps in zip(g.ensembl_gene_id, g.prev_symbol, strict=True):
        for s in str(ps).split("|") if isinstance(ps, str) else []:
            prev.setdefault(s.strip(), set()).add(e)
    for s, es in prev.items():
        if s not in out and len(es) == 1:
            out[s] = next(iter(es))
    return out


def own_target_masked(delta, targets, genes):
    """A copy of delta with each perturbation's own target gene set to NaN."""
    out = np.array(delta, dtype=np.float64)
    col = {g: j for j, g in enumerate(genes)}
    for i, t in enumerate(targets):
        j = col.get(t)
        if j is not None:
            out[i, j] = np.nan
    return out


def _spearman(x, ranked_y):
    """Spearman correlation of each column of x with a pre-ranked y."""
    rx = np.apply_along_axis(rankdata, 0, x)
    rx = rx - rx.mean(axis=0)
    ry = ranked_y - ranked_y.mean()
    return (rx * ry[:, None]).sum(axis=0) / np.sqrt((rx**2).sum(axis=0) * (ry**2).sum())


def program_s(delta, chronos, set_cols, pool_cols, rng, n_random=N_RANDOM):
    """rho for the program, median rho over random sets, and S.

    delta: perturbations x genes, own target already NaN.
    chronos: one score per perturbation; rows where it or the program score
      is missing are dropped.
    set_cols: column indices of the program's expressed genes.
    pool_cols: column indices random sets are drawn from (expressed genes).
    """
    set_cols = np.asarray(set_cols)
    score = np.nanmean(delta[:, set_cols], axis=1)
    keep = np.isfinite(chronos) & np.isfinite(score)
    ranked = rankdata(chronos[keep])
    rho = float(_spearman(score[keep, None], ranked)[0])
    k = len(set_cols)
    rand = np.empty((keep.sum(), n_random))
    d = delta[keep]
    for r in range(n_random):
        cols = rng.choice(pool_cols, size=k, replace=False)
        rand[:, r] = np.nanmean(d[:, cols], axis=1)
    rho_rand = _spearman(rand, ranked)
    med = float(np.median(rho_rand))
    return {"rho": rho, "rho_random_median": med, "S": med - rho, "n": int(keep.sum()), "k": k}
