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


def target_of(obs_name):
    """Trailing Ensembl id of an obs label, e.g. 10023_ZC3H18_P1P2_ENSG00000158545."""
    last = str(obs_name).rsplit("_", 1)[-1]
    return last if last.startswith("ENSG") else None


def load_pseudobulk(path, name=None):
    a = ad.read_h5ad(path)
    x = np.asarray(a.X, dtype=np.float64)
    return Pseudobulk(
        name=name or str(path).split("/")[-1],
        log_expr=np.log1p(x),  # raw-scale counts, so log before differencing
        is_control=a.obs["core_control"].to_numpy().astype(bool),
        targets=np.array([target_of(i) for i in a.obs.index], dtype=object),
        n_cells=a.obs["num_cells_filtered"].to_numpy(dtype=np.float64),
        genes=np.asarray(a.var.index),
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

    rows_of_a = {t: i for i, t in enumerate(a.targets) if t and not a.is_control[i]}
    rows_of_b = {t: i for i, t in enumerate(b.targets) if t and not b.is_control[i]}
    targets = sorted(set(rows_of_a) & set(rows_of_b))
    rows_a = np.array([rows_of_a[t] for t in targets])
    rows_b = np.array([rows_of_b[t] for t in targets])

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
    )
