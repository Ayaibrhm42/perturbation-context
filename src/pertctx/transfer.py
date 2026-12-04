"""Models that map one cell line's perturbation response onto another's.

All of these predict the target line's delta as a per-gene rescaling of the
source line's delta, so they differ only in where the scale comes from:

    GlobalScale    one number for every gene. The baseline to beat.
    PerGeneScale   a number per gene, fitted from the target line's responses
                   to the training perturbations, shrunk towards the global
                   number. Handles unseen perturbations in a line that has
                   already been screened.
    PerGeneAffine  as above, plus a per-gene offset, which is what makes the
                   "average response in the target line" baseline strong.
    FeatureScale   the scale is predicted from each gene's baseline expression
                   in both lines. This is the only one that could be applied
                   to a line with no perturbation data at all, since
                   unperturbed expression is always obtainable.
    EssentialityAffine
                   PerGeneAffine with a per-perturbation knob on the offset
                   and on the scale, set from features of the knocked-down
                   gene (DepMap essentiality). The only model here that knows
                   which gene was perturbed.

Every fit reduces to two sums per gene over the training perturbations,

    num[g] = sum_p  d_src[p,g] * d_tgt[p,g]
    den[g] = sum_p  d_src[p,g]^2

which is also all FeatureScale needs, because its design matrix contracts to
a small system weighted by den.
"""

from dataclasses import dataclass

import numpy as np


def _sums(d_src, d_tgt, weights):
    """Per-gene cross and square sums over the training perturbations."""
    num = np.nansum(weights * d_src * d_tgt, axis=0)
    den = np.nansum(weights * d_src * d_src, axis=0)
    return num, den


@dataclass
class GlobalScale:
    """One scale factor for all genes."""

    scale: float = 0.0

    def fit(self, d_src, d_tgt, weights, **_):
        num, den = _sums(d_src, d_tgt, weights)
        total = den.sum()
        self.scale = float(num.sum() / total) if total > 0 else 0.0
        return self

    def predict(self, d_src, **_):
        return self.scale * d_src


@dataclass
class PerGeneScale:
    """A scale per gene, shrunk towards the global scale.

    shrink is in units of the mean per-gene den, so shrink=0 is the unpooled
    per-gene fit and large shrink returns the global scale. Genes whose
    response in the source line barely varies carry little information, and
    the shrinkage is what stops their scales exploding.
    """

    shrink: float = 1.0
    scales: np.ndarray = None
    global_scale: float = 0.0

    def fit(self, d_src, d_tgt, weights, **_):
        num, den = _sums(d_src, d_tgt, weights)
        total = den.sum()
        self.global_scale = float(num.sum() / total) if total > 0 else 0.0
        prior = self.shrink * den.mean()
        self.scales = (num + prior * self.global_scale) / (den + prior)
        return self

    def predict(self, d_src, **_):
        return self.scales * d_src


@dataclass
class PerGeneAffine:
    """Per-gene scale and offset, both shrunk towards their pooled values."""

    shrink: float = 1.0
    scales: np.ndarray = None
    offsets: np.ndarray = None

    def fit(self, d_src, d_tgt, weights, **_):
        n = np.nansum(weights, axis=0)
        n_safe = np.where(n > 0, n, 1.0)
        mean_src = np.nansum(weights * d_src, axis=0) / n_safe
        mean_tgt = np.nansum(weights * d_tgt, axis=0) / n_safe

        cs = d_src - mean_src
        ct = d_tgt - mean_tgt
        num = np.nansum(weights * cs * ct, axis=0)
        den = np.nansum(weights * cs * cs, axis=0)

        total = den.sum()
        pooled = float(num.sum() / total) if total > 0 else 0.0
        prior = self.shrink * den.mean()
        self.scales = (num + prior * pooled) / (den + prior)
        self.offsets = mean_tgt - self.scales * mean_src
        return self

    def predict(self, d_src, **_):
        return self.offsets + self.scales * d_src


def expression_features(baseline_src, baseline_tgt):
    """Per-gene features available without any perturbation in the target line.

    Only unperturbed expression is used, which can always be measured for a
    new cell type, so a model built on these can be applied to a line that has
    never been screened.

    A fifth feature, min(src, tgt), was dropped: it is an exact linear
    combination of the others, since src + tgt = |src - tgt| + 2 min(src, tgt)
    identically. Including it left the design matrix rank 4 of 5, so the
    individual weights were not identified and only the ridge penalty picked
    among the equally good solutions. Predictions were unaffected -- the fitted
    scale vector lies in the same column space either way -- but the weights
    could not be read, which is why they appeared to flip sign between
    directions.
    """
    divergence = np.abs(baseline_src - baseline_tgt)
    cols = [
        np.ones_like(baseline_src),
        baseline_tgt,
        baseline_src,
        -divergence,
    ]
    phi = np.stack(cols, axis=1)
    # Standardise all but the intercept, to keep the small system well conditioned.
    rest = phi[:, 1:]
    sd = rest.std(axis=0)
    phi[:, 1:] = (rest - rest.mean(axis=0)) / np.where(sd > 0, sd, 1.0)
    return phi


@dataclass
class FeatureScale:
    """Scale predicted from a gene's baseline expression in both lines.

    Fitting  d_tgt[p,g] ~ (w . phi[g]) * d_src[p,g]  by least squares over all
    (p, g) contracts to a K x K system, because the only way the data enters is
    through the same per-gene num and den as the other models:

        (phi^T diag(den) phi) w = phi^T num
    """

    ridge: float = 1e-3
    weights_: np.ndarray = None
    scales: np.ndarray = None

    def fit(self, d_src, d_tgt, weights, phi=None, **_):
        num, den = _sums(d_src, d_tgt, weights)
        a = phi.T @ (den[:, None] * phi)
        b = phi.T @ num
        a = a + self.ridge * np.trace(a) / a.shape[0] * np.eye(a.shape[0])
        self.weights_ = np.linalg.solve(a, b)
        self.scales = phi @ self.weights_
        return self

    def predict(self, d_src, **_):
        return self.scales * d_src


@dataclass
class FeatureAffine:
    """Per-gene scale AND offset, both predicted from baseline expression.

    The zero-shot counterpart of PerGeneAffine. PerGeneAffine earns most of
    its advantage through the offset, while FeatureScale has no offset at all,
    so this closes that gap using only information obtainable for a cell line
    nobody has perturbed.

    Fitting  d_tgt[p,g] ~ (w . phi[g]) * d_src[p,g] + (u . phi[g])  by least
    squares over all (p, g) contracts to a 2K x 2K system, because the data
    enters only through five per-gene sums:

        [ phi' diag(Sxx) phi   phi' diag(Sx) phi ] [w]   [phi' Sxy]
        [ phi' diag(Sx)  phi   phi' diag(n)  phi ] [u] = [phi' Sy ]

    where n, Sx, Sy, Sxx and Sxy are the weighted count and the sums of x, y,
    x squared and x*y over the training perturbations for that gene.
    """

    ridge: float = 1e-3
    weights_: np.ndarray = None  # [w; u]: scale weights, then offset weights
    scales: np.ndarray = None
    offsets: np.ndarray = None

    def fit(self, d_src, d_tgt, weights, phi=None, **_):
        n = np.nansum(weights, axis=0)
        sx = np.nansum(weights * d_src, axis=0)
        sy = np.nansum(weights * d_tgt, axis=0)
        sxx = np.nansum(weights * d_src * d_src, axis=0)
        sxy = np.nansum(weights * d_src * d_tgt, axis=0)

        def block(v):
            return phi.T @ (v[:, None] * phi)

        k = phi.shape[1]
        a = np.empty((2 * k, 2 * k))
        a[:k, :k], a[:k, k:] = block(sxx), block(sx)
        a[k:, :k], a[k:, k:] = block(sx), block(n)
        b = np.concatenate([phi.T @ sxy, phi.T @ sy])

        a = a + self.ridge * np.trace(a) / a.shape[0] * np.eye(a.shape[0])
        self.weights_ = np.linalg.solve(a, b)
        self.scales = phi @ self.weights_[:k]
        self.offsets = phi @ self.weights_[k:]
        return self

    def predict(self, d_src, **_):
        return self.offsets + self.scales * d_src


@dataclass
class EssentialityAffine:
    """PerGeneAffine with a per-perturbation knob on each term.

        pred[p, g] = a[p] * offset[g] + b[p] * scale[g] * d_src[p, g]
        a[p] = 1 + f[p] . gamma        b[p] = 1 + f[p] . beta

    f[p] are perturbation features (here DepMap essentiality), standardised on
    the fit set. Each knob starts at 1, so with no information the model is
    exactly PerGeneAffine. A perturbation with a missing feature gets 0 for
    it after standardising, i.e. a neutral knob, not a guess.

    gamma reads as "one sd of this feature changes the shared response by
    gamma", beta as "and the perturbation-specific response by beta". That is
    2K numbers on top of PerGeneAffine, so there is little to overfit.

    Fitted by alternating two exact least-squares steps: per-gene offset and
    scale given the knobs, then gamma and beta given the per-gene terms.
    """

    shrink: float = 1.0
    ridge: float = 1e-3
    n_iter: int = 10
    scales: np.ndarray = None
    offsets: np.ndarray = None
    gamma: np.ndarray = None
    beta: np.ndarray = None
    mu_: np.ndarray = None
    sd_: np.ndarray = None

    def _standardise(self, pfeat):
        z = (np.asarray(pfeat, dtype=np.float64) - self.mu_) / self.sd_
        return np.where(np.isfinite(z), z, 0.0)

    def _knobs(self, f):
        return 1.0 + f @ self.gamma, 1.0 + f @ self.beta

    def _fit_genes(self, u, v, y, w):
        """Per-gene least squares y ~ offset*u + scale*v, scale shrunk to pooled.

        With u = 1 this is exactly PerGeneAffine.
        """
        suu = np.nansum(w * u * u, axis=0)
        suv = np.nansum(w * u * v, axis=0)
        svv = np.nansum(w * v * v, axis=0)
        suy = np.nansum(w * u * y, axis=0)
        svy = np.nansum(w * v * y, axis=0)
        suu_safe = np.where(suu > 0, suu, 1.0)
        den = svv - suv**2 / suu_safe  # v with u partialled out
        num = svy - suv * suy / suu_safe
        total = den.sum()
        pooled = float(num.sum() / total) if total > 0 else 0.0
        prior = self.shrink * den.mean()
        self.scales = (num + prior * pooled) / (den + prior)
        self.offsets = (suy - self.scales * suv) / suu_safe

    def _fit_knobs(self, f, x, y, w):
        """gamma, beta by ridge least squares, given per-gene terms."""
        o, s = self.offsets, self.scales
        sx = s * x
        r = y - o - sx  # what the neutral knobs leave unexplained
        c_oo = np.nansum(w * o * o, axis=1)
        c_os = np.nansum(w * o * sx, axis=1)
        c_ss = np.nansum(w * sx * sx, axis=1)
        k = f.shape[1]
        a = np.empty((2 * k, 2 * k))
        a[:k, :k] = f.T @ (c_oo[:, None] * f)
        a[:k, k:] = a[k:, :k] = f.T @ (c_os[:, None] * f)
        a[k:, k:] = f.T @ (c_ss[:, None] * f)
        b = np.concatenate(
            [f.T @ np.nansum(w * r * o, axis=1), f.T @ np.nansum(w * r * sx, axis=1)]
        )
        a = a + self.ridge * np.trace(a) / (2 * k) * np.eye(2 * k)
        # lstsq, not solve: a feature with no spread gives an all-zero block,
        # and the minimum-norm answer there is the neutral knob.
        theta = np.linalg.lstsq(a, b, rcond=None)[0]
        self.gamma, self.beta = theta[:k], theta[k:]

    def fit(self, d_src, d_tgt, weights, pfeat=None, **_):
        pfeat = np.asarray(pfeat, dtype=np.float64)
        self.mu_ = np.nanmean(pfeat, axis=0)
        sd = np.nanstd(pfeat, axis=0)
        self.sd_ = np.where(sd > 0, sd, 1.0)
        f = self._standardise(pfeat)
        w = np.where(np.isfinite(d_src) & np.isfinite(d_tgt), weights, 0.0)
        x, y = np.nan_to_num(d_src), np.nan_to_num(d_tgt)

        k = f.shape[1]
        self.gamma, self.beta = np.zeros(k), np.zeros(k)
        for _ in range(self.n_iter):
            ka, kb = self._knobs(f)
            self._fit_genes(np.broadcast_to(ka[:, None], x.shape), kb[:, None] * x, y, w)
            self._fit_knobs(f, x, y, w)
        return self

    def predict(self, d_src, pfeat=None, **_):
        ka, kb = self._knobs(self._standardise(pfeat))
        return ka[:, None] * self.offsets + kb[:, None] * self.scales * d_src


def oracle_knobs(offsets, scales, d_src, d_tgt, mask):
    """Best possible per-perturbation knobs, chosen by looking at the answer.

    For each perturbation, a and b are fitted to its own target response:

        pred[p, g] = a[p] * offsets[g] + b[p] * scales[g] * d_src[p, g]

    This is not a model; it cheats. It is the ceiling for any knob-setter
    built on these per-gene terms, so a real knob-setter (DepMap, or
    anything else) can be scored as the share of the gap from neutral knobs
    (a = b = 1, which is PerGeneAffine) to this ceiling that it closes.
    Entries where mask is False are left out of each fit.
    """
    pred = np.full(d_tgt.shape, np.nan)
    knobs = np.full((d_tgt.shape[0], 2), np.nan)
    for p in range(d_tgt.shape[0]):
        ok = mask[p] & np.isfinite(d_src[p]) & np.isfinite(d_tgt[p])
        if ok.sum() < 2:
            continue
        design = np.column_stack([offsets[ok], scales[ok] * d_src[p, ok]])
        knobs[p] = np.linalg.lstsq(design, d_tgt[p, ok], rcond=None)[0]
        pred[p] = knobs[p, 0] * offsets + knobs[p, 1] * scales * d_src[p]
    return pred, knobs
