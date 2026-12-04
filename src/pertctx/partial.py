"""Partial Spearman correlation, with a paired bootstrap.

partial_spearman(x, y, z) is the correlation between x and y once what z
predicts about each is taken out: rank all three, regress the ranks of x and
of y on the ranks of z, and correlate the residuals. It is used where two
essentiality scores are on different scales, so a plain difference such as
"line minus all-line average" is not meaningful (docs/predictions-same-stock.md).
"""

import numpy as np
from scipy.stats import rankdata


def _residual(r, rz):
    zc = rz - rz.mean()
    rc = r - r.mean()
    return rc - zc * (zc @ rc) / (zc @ zc)


def partial_spearman(x, y, z):
    """Spearman correlation of x and y controlling for z; NaN rows dropped."""
    x, y, z = (np.asarray(a, float) for a in (x, y, z))
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
    rz = rankdata(z[ok])
    ex, ey = _residual(rankdata(x[ok]), rz), _residual(rankdata(y[ok]), rz)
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
