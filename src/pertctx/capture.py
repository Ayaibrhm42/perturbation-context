"""How much of a line's real response does a transfer prediction capture?

A first version of this module split the target's response into a part
shared with the source and a part specific to the target, using the
symmetric decomposition of docs/interaction-measurement.md. On real data it
gave impossible values (shares below -100% or above 100%): that
decomposition assumes both lines respond with the same overall strength,
and they do not, so differences in response size were counted as
line-specific and some denominators came out near zero. It was replaced by
the measure below, which makes no such assumption.

For a target delta y_t and a prediction p = a + c * y_s, built from the
source delta and from other perturbations only:

    real signal        = sum(y_t^2) - sum(v_t)
    expected noise     = sum(v_t) + sum(c^2 * v_s)
    unexplained signal = sum((y_t - p)^2) - expected noise

v_t and v_s are the noise variances of each value. The expected noise is the
part of the squared error that no prediction could remove: the target's own
noise, plus the source noise the prediction carries in. So

    captured = 1 - unexplained signal / real signal

is the share of the target's real (noise-free) response the prediction gets
right. It is the noise-corrected version of "% error removed vs zero".
"""

import numpy as np


def captured(y_t, pred, slope, noise_t, noise_s, mask):
    """Real signal, unexplained signal and the captured share.

    All arguments are perturbations x genes arrays or broadcastable to them
    (noise as variances); entries outside mask, or not finite, are ignored.
    """
    arrays = [np.broadcast_to(a, np.shape(y_t)) for a in (y_t, pred, slope, noise_t, noise_s)]
    ok = np.asarray(mask, bool) & np.all([np.isfinite(a) for a in arrays], axis=0)
    yt, p, c, vt, vs = (a[ok] for a in arrays)
    signal = float(np.sum(yt**2) - np.sum(vt))
    noise = float(np.sum(vt) + np.sum(c**2 * vs))
    unexplained = float(np.sum((yt - p) ** 2) - noise)
    return {
        "n": int(ok.sum()),
        "signal": signal,
        "expected_noise": noise,
        "unexplained": unexplained,
        "captured": 1.0 - unexplained / signal if signal > 0 else np.nan,
    }
