"""Per-perturbation essentiality from DepMap CRISPR screens.

The transfer models so far know about each measured gene but nothing about
which gene was knocked down. DepMap knocked out every gene in ~1,100 lines
and recorded how much growth dropped (Chronos gene effect: 0 = no effect,
-1 = as harmful as a typical essential gene). That is a direct clue to how
hard a perturbation hits a given line, and whether it hits one line harder
than another.

Matching goes Ensembl id -> Entrez id through DepMap's own Gene.csv, because
score columns are headed "SYMBOL (ENTREZ)" and symbols get renamed while
Entrez ids do not. Lines are found by name in Model.csv rather than by typed
ACH- ids.

RPE1 is not in DepMap. Its closest entries are RPE1-ss clones, derived from
hTERT RPE-1 and each carrying different whole-chromosome gains or losses.
Their scores are averaged as a stand-in, which smooths out any one clone's
chromosome-specific shifts. This is a proxy and is reported as one.
"""

import numpy as np
import pandas as pd

# How each screen's cell line is named in DepMap's Model.csv
# (StrippedCellLineName). RPE1 matches every RPE1-ss clone.
LINE_PATTERNS = {
    "K562": r"^K562$",
    "RPE1": r"^RPE1SS\d+$",
    "HEPG2": r"^HEPG2$",
    "JURKAT": r"^JURKAT$",
    "HCT116": r"^HCT116$",
}


def load_gene_effect(path):
    """Chronos scores as lines x Entrez id."""
    ge = pd.read_csv(path, index_col=0)
    ge.columns = [int(c.rsplit("(", 1)[1].rstrip(")")) for c in ge.columns]
    return ge


def ensembl_to_entrez(gene_csv):
    """Ensembl gene id -> Entrez id, from DepMap's Gene.csv."""
    g = pd.read_csv(gene_csv, usecols=["ensembl_gene_id", "entrez_id"]).dropna()
    return {e: int(z) for e, z in zip(g.ensembl_gene_id, g.entrez_id, strict=True)}


def line_models(model_csv, gene_effect, line):
    """DepMap model ids for a screen's cell line that were CRISPR-screened."""
    pattern = LINE_PATTERNS[line.upper()]
    m = pd.read_csv(model_csv, usecols=["ModelID", "StrippedCellLineName"])
    hits = m.loc[m.StrippedCellLineName.str.upper().str.match(pattern), "ModelID"]
    screened = [i for i in hits if i in gene_effect.index]
    if not screened:
        raise ValueError(f"no CRISPR-screened DepMap model matches {line}")
    return screened


def essentiality(targets, gene_effect, e2z, models=None):
    """One score per target: mean over `models`, or over every line if None.

    NaN where the target has no Entrez id or was never screened.
    """
    rows = gene_effect if models is None else gene_effect.loc[models]
    per_gene = rows.mean(axis=0, skipna=True)
    out = np.full(len(targets), np.nan)
    for i, t in enumerate(targets):
        z = e2z.get(t)
        if z is not None and z in per_gene.index:
            out[i] = per_gene[z]
    return out


def transfer_features(targets, src_line, tgt_line, gene_effect_csv, gene_csv, model_csv):
    """Columns: source score, target score, target minus source, all-line mean.

    Returns (features, names, models) where models records which DepMap lines
    stood in for each screen, so the proxy is visible in the output.
    """
    ge = load_gene_effect(gene_effect_csv)
    e2z = ensembl_to_entrez(gene_csv)
    src_models = line_models(model_csv, ge, src_line)
    tgt_models = line_models(model_csv, ge, tgt_line)
    src = essentiality(targets, ge, e2z, src_models)
    tgt = essentiality(targets, ge, e2z, tgt_models)
    pan = essentiality(targets, ge, e2z)
    names = ["chronos_src", "chronos_tgt", "chronos_tgt_minus_src", "chronos_all_lines"]
    return (
        np.column_stack([src, tgt, tgt - src, pan]),
        names,
        {
            src_line: src_models,
            tgt_line: tgt_models,
        },
    )
