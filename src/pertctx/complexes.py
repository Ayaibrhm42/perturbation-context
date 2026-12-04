"""Group perturbations by shared protein complex, for leakage-free splits.

Knocking down any subunit of the same machine (the ribosome, the proteasome)
gives a similar response. If one subunit is fitted and another tested, the
test is easier than "an unseen perturbation" implies. Perturbations are
therefore grouped, and whole groups are kept on one side of a split.

Complexes come from the EMBL-EBI Complex Portal (curated human complexes,
`complextab/9606.tsv`). Participants are UniProt accessions; they are mapped
to Ensembl gene ids through DepMap's Gene.csv. Two perturbed genes are in the
same group if any chain of shared complexes links them (connected components).
"""

import re

import numpy as np
import pandas as pd


def uniprot_to_ensembl(gene_csv):
    """UniProt accession -> set of Ensembl gene ids, from DepMap's Gene.csv."""
    g = pd.read_csv(gene_csv, usecols=["ensembl_gene_id", "uniprot_ids"]).dropna()
    out = {}
    for e, ids in zip(g.ensembl_gene_id, g.uniprot_ids, strict=True):
        for u in re.split(r"[|;, ]+", str(ids)):
            if u:
                out.setdefault(u, set()).add(e)
    return out


def _accession(token):
    """P84022(1) -> P84022; P12345-2(1) -> P12345. Non-protein ids pass through."""
    return re.sub(r"\(.*\)$", "", token.strip()).split("-")[0]


def load_complexes(complex_tsv, gene_csv):
    """Complex accession -> set of Ensembl gene ids, for complexes of two or more genes.

    Uses the expanded participant list, in which sub-complexes are replaced by
    their own proteins.
    """
    u2e = uniprot_to_ensembl(gene_csv)
    cp = pd.read_csv(complex_tsv, sep="\t", usecols=["#Complex ac", "Expanded participant list"])
    out = {}
    for ac, parts in zip(cp["#Complex ac"], cp["Expanded participant list"], strict=True):
        genes = set()
        for tok in str(parts).split("|"):
            genes |= u2e.get(_accession(tok), set())
        if len(genes) >= 2:
            out[ac] = genes
    return out


def complex_groups(targets, complexes):
    """One integer group id per target; targets sharing a complex share an id."""
    targets = list(targets)
    parent = list(range(len(targets)))
    index = {t: i for i, t in enumerate(targets)}

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for genes in complexes.values():
        hit = sorted(index[g] for g in genes if g in index)
        for j in hit[1:]:
            parent[find(j)] = find(hit[0])
    roots = [find(i) for i in range(len(targets))]
    relabel = {r: k for k, r in enumerate(dict.fromkeys(roots))}
    return np.array([relabel[r] for r in roots])


def group_thirds(groups, rng):
    """Split row indices into three near-equal parts without splitting a group.

    Groups are shuffled, then placed largest first into whichever part is
    currently smallest, so one big group cannot unbalance the split. The three
    parts are returned in random order, so the largest group is not always in
    the first (the fit set, as callers use it).
    """
    ids = np.unique(groups)
    rng.shuffle(ids)
    sizes = {g: int((groups == g).sum()) for g in ids}
    order = sorted(ids, key=lambda g: -sizes[g])  # stable: ties keep shuffled order
    parts, totals = [[], [], []], [0, 0, 0]
    for g in order:
        k = int(np.argmin(totals))
        parts[k].append(g)
        totals[k] += sizes[g]
    return [np.flatnonzero(np.isin(groups, parts[k])) for k in rng.permutation(3)]
