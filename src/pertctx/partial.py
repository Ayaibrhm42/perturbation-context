"""Partial Spearman correlation, with a paired bootstrap.

partial_spearman(x, y, z) is the correlation between x and y once what z
predicts about each is taken out: rank all three, regress the ranks of x and
of y on the ranks of z, and correlate the residuals. It is used where two
essentiality scores are on different scales, so a plain difference such as
"line minus all-line average" is not meaningful (docs/predictions-same-stock.md).
"""

import numpy as np
from scipy.stats import rankdata


def _residual(r, design):
    coef, *_ = np.linalg.lstsq(design, r, rcond=None)
    return r - design @ coef


def partial_spearman(x, y, z):
    """Spearman correlation of x and y controlling for z; NaN rows dropped.

    z is one variable (shape n) or several (shape n x k); each is ranked.
    """
    x, y = np.asarray(x, float), np.asarray(y, float)
    z = np.asarray(z, float).reshape(len(x), -1)
    ok = np.isfinite(x) & np.isfinite(y) & np.all(np.isfinite(z), axis=1)
    rz = np.apply_along_axis(rankdata, 0, z[ok])
    design = np.column_stack([np.ones(ok.sum()), rz])
    ex = _residual(rankdata(x[ok]), design)
    ey = _residual(rankdata(y[ok]), design)
    return float(ex @ ey / np.sqrt((ex @ ex) * (ey @ ey)))


def boot_partial(x, ys, z, n_boot, seed):
    """Bootstrap partial_spearman(x, y, z) for each y in ys on shared resamples.

    Rows are resampled with one generator, so the values for different ys are
    paired and their differences can be read directly. Returns an
    (n_boot, len(ys)) array.
    """
    x, z = np.asarray(x, float), np.asarray(z, float)
    ys = [np.asarray(y, float) for y in ys]
    rng = np.random.default_rng(seed)
    n = len(x)
    out = np.empty((n_boot, len(ys)))
    for i in range(n_boot):
        idx = rng.integers(0, n, n)
        for j, y in enumerate(ys):
            out[i, j] = partial_spearman(x[idx], y[idx], z[idx])
    return out
