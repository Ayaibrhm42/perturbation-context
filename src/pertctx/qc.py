"""Quality control for pseudobulk screens: did each knockdown actually work?

A CRISPRi guide that fails to lower its target gives a profile that looks
like "nothing happened" for the wrong reason, which dilutes every comparison
it enters. The check uses only the target gene's own column, which every
analysis masks out, so applying it does not look at anything being predicted.
See the cleaning rules in docs/predictions-p53.md.
"""

from dataclasses import replace

import numpy as np

from pertctx.deltas import Pseudobulk

MAX_REMAINING = 0.5


def remaining_fraction(bulk: Pseudobulk):
    """Target gene's mean count in each profile over its control mean.

    NaN for controls, untargeted rows, targets not measured, and targets with
    no control expression to compare against.
    """
    col = {g: j for j, g in enumerate(bulk.genes)}
    counts = np.expm1(bulk.log_expr)
    ctrl = counts[bulk.is_control].mean(axis=0)
    out = np.full(len(bulk.targets), np.nan)
    for i, t in enumerate(bulk.targets):
        j = col.get(t) if t else None
        if j is not None and not bulk.is_control[i] and ctrl[j] > 0:
            out[i] = counts[i, j] / ctrl[j]
    return out


def knockdown_passes(bulk: Pseudobulk, max_remaining=MAX_REMAINING):
    """True for every row except perturbations whose target clearly stayed up.

    Controls, and perturbations whose target cannot be measured, pass.
    """
    rem = remaining_fraction(bulk)
    return ~(np.isfinite(rem) & (rem >= max_remaining))


def keep_rows(bulk: Pseudobulk, keep):
    """A copy of the screen with only the rows where keep is True."""
    keep = np.asarray(keep, dtype=bool)

    def take(a):
        return None if a is None else np.asarray(a)[keep]

    return replace(
        bulk,
        log_expr=bulk.log_expr[keep],
        is_control=bulk.is_control[keep],
        targets=bulk.targets[keep],
        n_cells=bulk.n_cells[keep],
        guides=take(bulk.guides),
        labels=take(bulk.labels),
    )


def clean(bulk: Pseudobulk, knockdown=True, min_cells=0):
    """Apply the cleaning rules. Controls are always kept."""
    keep = np.ones(len(bulk.targets), dtype=bool)
    if knockdown:
        keep &= knockdown_passes(bulk)
    if min_cells:
        keep &= bulk.is_control | (bulk.n_cells >= min_cells)
    return keep_rows(bulk, keep)
