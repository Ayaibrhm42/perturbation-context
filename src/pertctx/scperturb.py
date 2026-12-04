"""Pseudobulk a scPerturb single-cell screen into the form pertctx.deltas expects.

Replogle publishes pseudobulk directly; scPerturb's harmonised files are single
cell. To compare them the pseudobulk has to be built the same way, so this
reproduces Replogle's recipe rather than inventing one:

  * a profile is the mean UMI count per cell over the cells of one perturbation,
    not a library-size-normalised mean (Replogle's own bulk profiles have row
    sums spanning 6.6k to 28.7k, so they are not normalised to a common total);
  * each non-targeting guide forms its own control profile, which is what gives
    `pertctx.deltas` several control rows to measure a noise floor from. Where a
    file records no guide identity for controls, control cells are split into
    groups of comparable size instead, and `control_grouping` says which
    happened so the write-up can state it.

Perturbation ids are mapped to Ensembl gene ids, because scPerturb labels
perturbations by gene symbol while Replogle's pseudobulk labels them by
Ensembl id, and `align` matches on the id string.

Cells are read in chunks so a 1.3 GB file does not have to be held in memory
as a dense array.
"""

from dataclasses import dataclass

import anndata as ad
import numpy as np
import scipy.sparse as sp

from pertctx.deltas import Pseudobulk

CONTROL_LABELS = {"control", "non-targeting", "nontargeting", "ntc", "unperturbed"}
GUIDE_COLUMNS = ("guide_id", "sgRNA", "guide", "grna", "sgrna_id")
CHUNK = 20_000


@dataclass
class PseudobulkReport:
    """What the pseudobulking did, for the write-up to quote."""

    name: str
    n_cells: int
    n_cells_used: int
    n_profiles: int
    n_control_profiles: int
    n_perturbations_mapped: int
    n_perturbations_unmapped: int
    control_grouping: str
    dropped_multi_perturbation: int


def symbol_to_ensembl(path):
    """Map gene symbol -> Ensembl id from a file whose var carries both.

    Taken from a data file's own var table rather than an outside annotation,
    so the mapping is the one the screens themselves were quantified against.
    """
    var = ad.read_h5ad(path, backed="r").var
    if "gene_name" not in var.columns:
        raise ValueError(f"{path} has no var['gene_name'] to build a symbol map from")
    out = {}
    for ensg, sym in zip(var.index.astype(str), var["gene_name"].astype(str), strict=True):
        if sym and sym != "nan" and sym not in out:
            out[sym] = ensg
    return out


def _control_mask(labels):
    lowered = np.array([str(x).strip().lower() for x in labels])
    return np.isin(lowered, list(CONTROL_LABELS))


def _control_groups(obs, is_control, group_cells, seed):
    """One group id per control cell, and a description of how they were formed."""
    for col in GUIDE_COLUMNS:
        if col in obs.columns:
            guides = obs[col].to_numpy().astype(str)[is_control]
            if len(np.unique(guides)) > 1:
                return guides, f"by {col} ({len(np.unique(guides))} guides)"
    n = int(is_control.sum())
    n_groups = max(2, n // group_cells)
    rng = np.random.default_rng(seed)
    ids = rng.permutation(n) % n_groups
    return (
        np.array([f"control_group_{i}" for i in ids]),
        f"no guide column; {n_groups} random groups of about {n // n_groups} cells",
    )


def pseudobulk_scperturb(path, name=None, symbol_map=None, group_cells=100, seed=0):
    """Mean counts per cell per perturbation, as a `Pseudobulk`.

    symbol_map turns a perturbation's gene symbol into the Ensembl id that
    Replogle's pseudobulk uses. Perturbations whose symbol is not in the map
    are kept as profiles but get no target id, so `align` ignores them.
    """
    handle = ad.read_h5ad(path, backed="r")
    obs = handle.obs
    label = name or str(path).split("/")[-1]

    if "perturbation" not in obs.columns:
        raise ValueError(f"{path} has no obs['perturbation']")
    perts = obs["perturbation"].to_numpy().astype(str)
    is_control = _control_mask(perts)

    # Combinatorial perturbations cannot be matched to a single target gene.
    if "nperts" in obs.columns:
        nperts = obs["nperts"].to_numpy(dtype=float)
        single = np.isnan(nperts) | (nperts <= 1) | is_control
    else:
        single = np.array(["_" not in p for p in perts]) | is_control
    dropped = int((~single).sum())

    group = np.array(perts, dtype=object)
    control_ids, grouping = _control_groups(obs, is_control, group_cells, seed)
    group[is_control] = control_ids
    group[~single] = None

    # Which group names are controls is recorded here rather than guessed from
    # the name later: when controls are grouped by guide, their names are guide
    # ids like "NTC_0012" that no label test would recognise as a control.
    control_names = set(group[is_control])

    keep = np.array([g is not None for g in group])
    names = sorted({g for g in group[keep]})
    index = {g: i for i, g in enumerate(names)}
    codes = np.full(len(group), -1, dtype=np.int64)
    codes[keep] = [index[g] for g in group[keep]]

    n_genes = handle.n_vars
    totals = np.zeros((len(names), n_genes), dtype=np.float64)
    counts = np.zeros(len(names), dtype=np.float64)
    for start in range(0, handle.n_obs, CHUNK):
        stop = min(start + CHUNK, handle.n_obs)
        block_codes = codes[start:stop]
        if not (block_codes >= 0).any():
            continue
        block = handle.X[start:stop]
        block = block.toarray() if sp.issparse(block) else np.asarray(block)
        block = block.astype(np.float64, copy=False)
        for code in np.unique(block_codes[block_codes >= 0]):
            rows = block_codes == code
            totals[code] += block[rows].sum(axis=0)
            counts[code] += rows.sum()
    means = totals / counts[:, None]

    control_rows = np.array([n in control_names for n in names])

    smap = symbol_map or {}
    targets = np.array(
        [None if control_rows[i] else smap.get(names[i]) for i in range(len(names))],
        dtype=object,
    )
    mapped = sum(1 for i, t in enumerate(targets) if t)
    unmapped = int((~control_rows).sum()) - mapped

    report = PseudobulkReport(
        name=label,
        n_cells=int(handle.n_obs),
        n_cells_used=int(counts.sum()),
        n_profiles=len(names),
        n_control_profiles=int(control_rows.sum()),
        n_perturbations_mapped=mapped,
        n_perturbations_unmapped=unmapped,
        control_grouping=grouping,
        dropped_multi_perturbation=dropped,
    )
    bulk = Pseudobulk(
        name=label,
        log_expr=np.log1p(means),
        is_control=control_rows,
        targets=targets,
        n_cells=counts,
        genes=np.asarray(handle.var.index.astype(str)),
    )
    return bulk, report
