"""Perturbation deltas from Replogle-style pseudobulk, aligned across lines.

A delta is a perturbed profile minus its own line's control mean, in log space,
so a constant difference in baseline expression between two lines cancels and
the value reads as a log fold change.

Used by both scripts/measure_interaction.py and scripts/baselines.py, so the
two cannot disagree about how a delta is defined.
"""

from dataclasses import dataclass

import anndata as ad
import numpy as np


@dataclass
class Pseudobulk:
    """One cell line's pseudobulk screen."""

    name: str
    log_expr: np.ndarray  # log1p expression, obs x var
    is_control: np.ndarray  # bool mask over obs
    targets: np.ndarray  # perturbed gene id per obs, None for unparsed
    n_cells: np.ndarray  # cells behind each pseudobulk profile
    genes: np.ndarray  # var index (Ensembl ids)
    guides: np.ndarray = None  # guide-pair tag per obs (P1, P2, P1P2, ...), if known
    labels: np.ndarray = None  # profile name per obs, if built here rather than read


def target_of(obs_name):
    """Trailing Ensembl id of an obs label, e.g. 10023_ZC3H18_P1P2_ENSG00000158545."""
    last = str(obs_name).rsplit("_", 1)[-1]
    return last if last.startswith("ENSG") else None


def guide_of(obs_name):
    """Guide-pair tag of an obs label: P1P2 in 10023_ZC3H18_P1P2_ENSG00000158545.

    Genes with more than one transcription start site were targeted by a
    separate guide pair per start site (P1, P2) or one covering both (P1P2),
    and each is its own row.
    """
    parts = str(obs_name).rsplit("_", 2)
    return parts[1] if len(parts) == 3 and target_of(obs_name) else None


def load_pseudobulk(path, name=None):
    """Read a Replogle-layout pseudobulk file, on the common depth scale.

    The depth factor (pertctx.depth) multiplies the mean counts before the
    log, so every line meets the pseudocount at the same depth.
    """
    from pertctx.depth import factor_for  # here, as depth imports config

    a = ad.read_h5ad(path)
    x = np.asarray(a.X, dtype=np.float64) * factor_for(path)
    return Pseudobulk(
        name=name or str(path).split("/")[-1],
        log_expr=np.log1p(x),  # raw-scale counts, so log before differencing
        is_control=a.obs["core_control"].to_numpy().astype(bool),
        targets=np.array([target_of(i) for i in a.obs.index], dtype=object),
        n_cells=a.obs["num_cells_filtered"].to_numpy(dtype=np.float64),
        genes=np.asarray(a.var.index),
        guides=np.array([guide_of(i) for i in a.obs.index], dtype=object),
    )


@dataclass
class AlignedDeltas:
    """Two lines' deltas over the genes and perturbations they share."""

    genes: np.ndarray
    targets: list  # perturbation ids, row order of delta_a / delta_b
    delta_a: np.ndarray  # perturbations x genes
    delta_b: np.ndarray
    baseline_a: np.ndarray  # control mean profile, per gene
    baseline_b: np.ndarray
    n_cells_a: np.ndarray
    n_cells_b: np.ndarray
    noise_var: float  # per-observation noise, measured from controls
    noise_var_a: float
    noise_var_b: float
    target_gene_mask: np.ndarray  # False at each perturbation's own target
    n_unmatched_guides: int = 0  # targets compared with different guide pairs

    @property
    def expressed(self):
        """Genes above a low-expression cut in both lines."""
        cut = np.log1p(0.5)
        return (self.baseline_a > cut) & (self.baseline_b > cut)

    def well_powered(self, min_cells=100):
        return (self.n_cells_a >= min_cells) & (self.n_cells_b >= min_cells)


def _control_noise(log_expr, is_control, cols, baseline):
    """Per-observation noise variance, from the spread of control profiles.

    Controls carry no true perturbation effect, so their scatter about the
    control mean is measurement noise. Divided by (n - n_genes) because the
    mean subtracted was computed from these same rows.
    """
    resid = log_expr[is_control][:, cols] - baseline
    if resid.shape[0] < 2:
        return float("nan")
    return float((resid**2).sum() / (resid.size - resid.shape[1]))


def _mean_ignoring_nan(*values):
    """Mean of the values that are finite, or NaN if none are.

    np.nanmean warns on an all-NaN input, which happens legitimately when a
    screen has too few controls to estimate noise from.
    """
    finite = [v for v in values if not np.isnan(v)]
    return float(np.mean(finite)) if finite else float("nan")


def _rows_by_target(p):
    out = {}
    for i, t in enumerate(p.targets):
        if t and not p.is_control[i]:
            out.setdefault(t, []).append(i)
    return out


def _guide(p, i):
    return None if p.guides is None else p.guides[i]


def match_rows(a, b):
    """One row per shared target in each line, using the same guide pair in both.

    A gene targeted by several guide pairs has several rows. Comparing one
    line's P1 row with the other's P2 row would compare different reagents,
    so the pair must be one both lines have. Among those, the pair whose
    weaker-measured line has the most cells is used, so neither side is the
    noisy one. Without guide information the row with the most cells is used.

    Returns (targets, rows_a, rows_b, n_unmatched), where n_unmatched counts
    targets where both lines record guides but share none.
    """
    ra, rb = _rows_by_target(a), _rows_by_target(b)
    targets = sorted(set(ra) & set(rb))
    rows_a, rows_b, unmatched = [], [], 0
    for t in targets:
        best_a, best_b = {}, {}
        for p, rows, best in ((a, ra[t], best_a), (b, rb[t], best_b)):
            for i in rows:
                g = _guide(p, i)
                if g is not None and (g not in best or p.n_cells[i] > p.n_cells[best[g]]):
                    best[g] = i
        common = sorted(set(best_a) & set(best_b))
        if common:
            g = max(common, key=lambda g: min(a.n_cells[best_a[g]], b.n_cells[best_b[g]]))
            ia, ib = best_a[g], best_b[g]
        else:
            unmatched += bool(best_a and best_b)
            ia = max(ra[t], key=lambda i: a.n_cells[i])
            ib = max(rb[t], key=lambda i: b.n_cells[i])
        rows_a.append(ia)
        rows_b.append(ib)
    return targets, np.array(rows_a, dtype=int), np.array(rows_b, dtype=int), unmatched


def align(a: Pseudobulk, b: Pseudobulk) -> AlignedDeltas:
    genes = np.array(sorted(set(a.genes) & set(b.genes)))
    idx_a = {g: i for i, g in enumerate(a.genes)}
    idx_b = {g: i for i, g in enumerate(b.genes)}
    cols_a = np.array([idx_a[g] for g in genes])
    cols_b = np.array([idx_b[g] for g in genes])

    base_a = a.log_expr[a.is_control][:, cols_a].mean(axis=0)
    base_b = b.log_expr[b.is_control][:, cols_b].mean(axis=0)

    v_a = _control_noise(a.log_expr, a.is_control, cols_a, base_a)
    v_b = _control_noise(b.log_expr, b.is_control, cols_b, base_b)

    targets, rows_a, rows_b, n_unmatched = match_rows(a, b)

    delta_a = a.log_expr[np.ix_(rows_a, cols_a)] - base_a
    delta_b = b.log_expr[np.ix_(rows_b, cols_b)] - base_b

    # A knockdown lowering its own target is trivially shared across lines.
    position = {g: j for j, g in enumerate(genes)}
    mask = np.ones_like(delta_a, dtype=bool)
    for row, t in enumerate(targets):
        j = position.get(t)
        if j is not None:
            mask[row, j] = False

    return AlignedDeltas(
        genes=genes,
        targets=targets,
        delta_a=delta_a,
        delta_b=delta_b,
        baseline_a=base_a,
        baseline_b=base_b,
        n_cells_a=a.n_cells[rows_a],
        n_cells_b=b.n_cells[rows_b],
        noise_var=_mean_ignoring_nan(v_a, v_b),
        noise_var_a=v_a,
        noise_var_b=v_b,
        target_gene_mask=mask,
        n_unmatched_guides=n_unmatched,
    )
