"""Adopted ED9 participant-paired inference; original RNG stream preserved."""
import numpy as np
from scipy import stats


def holm(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    out = np.empty_like(p)
    out[order] = np.minimum(1, np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
    return out


def paired(x, y, rng, permutations, bootstrap):
    """x-y; sign flips and bootstrap apply to whole participant rows."""
    d = np.asarray(x) - np.asarray(y)
    assert d.ndim == 2 and np.isfinite(d).all()
    n, m = d.shape
    mean, sd = d.mean(0), d.std(0, ddof=1)
    assert n > 2 and (sd > 0).all()
    t = mean / (sd / np.sqrt(n))
    exceed = np.zeros(m, int)
    # With fixed sum(d**2), |paired t| is monotone in |sum(d)| under signs.
    threshold = np.abs(d.sum(0)) - 1e-12
    for start in range(0, permutations, 256):
        signs = rng.integers(0, 2, (min(256, permutations-start), n)) * 2.0 - 1
        exceed += (np.abs(signs @ d) >= threshold).sum(0)
    p = (exceed + 1) / (permutations + 1)
    draws = np.empty((bootstrap, m))
    for start in range(0, bootstrap, 64):
        ix = rng.integers(n, size=(min(64, bootstrap-start), n))
        draws[start:start+len(ix)] = d[ix].mean(1)
    lo, hi = np.quantile(draws, [.025, .975], axis=0)
    return dict(mean_x=x.mean(0), mean_y=y.mean(0), difference=mean,
                ci_low=lo, ci_high=hi, dz=mean/sd, paired_t=t,
                paired_t_p=2*stats.t.sf(np.abs(t), n-1),
                signflip_p=p, holm27_p=holm(p))

