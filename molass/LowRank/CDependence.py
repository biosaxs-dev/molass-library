"""
    LowRank.CDependence.py

    Is the low-q change along a peak a single-valued function of the concentration (molass-library#476)?
    "Rule B" of molass-researcher experiment 70: an interparticle (c^2) effect depresses the lowest q by the same amount at the same concentration,
    on the rise and on the fall; another species or a drift follows the time instead. The concentration proxy is the intensity of the upper part of
    the Guinier region itself (q Rg 0.8-1.2), so no UV curve and no elution model is needed.

    Limits: the thresholds are provisional (tuned in experiment 70); a baseline offset above about 5 % passes (it is single-valued in c too); the
    proxy is unreliable for a minor peak that overlaps a neighbour.
"""
import numpy as np

T_C_MIN = 8.0             # |t| of the concentration term from which the low-q change is called a function of c
T_TIME_MAX = 6.0          # |t| of the time term from which the change follows time
RISE_FALL_MAX = 3.0       # |z| between the slopes on the rise and the fall from which they differ
LEVEL = 0.2               # frames whose anchor intensity is at least this fraction of the apex are used
N_LOW = 6                 # number of lowest q rows
ANCHOR = (0.8, 1.2)       # q*Rg of the concentration proxy
MIN_FRAMES = 10
C_BINS = ((0.12, 0.25), (0.25, 0.45), (0.45, 0.7), (0.7, 1.01))
MIN_BIN_FRAMES = 4


def _regions(qv, M, E, window):
    """``(cols, rg, low, anchor)`` of a peak window, or ``None`` when the Rg or the q regions cannot be had."""
    from molass.Guinier.RgEstimator import RgEstimator
    cols = np.arange(max(0, int(window[0])), min(M.shape[1], int(window[1])))
    if len(cols) < MIN_FRAMES:
        return None
    total = M[:, cols].sum(axis=0)
    half = cols[total >= 0.5 * total.max()]
    profile = M[:, half].mean(axis=1)
    error = np.sqrt((E[:, half] ** 2).sum(axis=1)) / len(half)
    rg = RgEstimator(np.array([qv, profile, error]).T).Rg
    if rg is None or not np.isfinite(rg) or rg <= 0:
        return None
    low = np.flatnonzero(qv * rg <= 1.3)[:N_LOW]
    anchor = np.flatnonzero((qv * rg >= ANCHOR[0]) & (qv * rg <= ANCHOR[1]))
    if len(low) < 3 or len(anchor) < 3 or qv[low[-1]] * rg >= ANCHOR[0]:      # the lowest q was cut away
        return None
    return cols, float(rg), low, anchor


def _wls(X, y, sigma):
    Xw, yw = X / sigma[:, None], y / sigma
    beta = np.linalg.lstsq(Xw, yw, rcond=None)[0]
    res = yw - Xw @ beta
    chi2 = float(res @ res / max(len(y) - X.shape[1], 1))
    cov = np.linalg.pinv(Xw.T @ Xw) * max(1.0, chi2)
    return beta, np.sqrt(np.diag(cov))


def c_dependence(qv, M, E, window):
    """Test whether the low-q change over the frames of ``window`` (column indices ``(start, stop)``) follows the concentration.

    Use when: a rank-2 (interparticle) correction is to be trusted only if the low-q change is a function of the concentration, not of time.

    Returns ``None`` when it cannot be tested (no Rg, the lowest q cut away, fewer than 10 usable frames, no stated error), else a dict: ``verdict``
    (``'c-function'``: a single-valued function of c, as a c^2 term is; ``'loop'``: it follows time or differs between the rise and the fall,
    another species or a drift; ``'none'``: no readable change), ``t_c``, ``t_time``, ``rise_fall_z``, ``b`` (the relative change per unit c,
    negative: repulsive), ``rg``, ``n_frames``.
    """
    if E is None:
        return None
    qv, M, E = np.asarray(qv, float), np.asarray(M, float), np.asarray(E, float)
    found = _regions(qv, M, E, window)
    if found is None:
        return None
    cols, rg, low, anchor = found
    a_all = M[np.ix_(anchor, cols)].mean(axis=0)
    use = a_all >= LEVEL * a_all.max()
    t, a = cols[use], a_all[use]
    if len(t) < MIN_FRAMES or a.max() <= 0:
        return None
    c = a / a.max()
    tau = (t - t.mean()) / (t.max() - t.min())
    sa = np.sqrt((E[np.ix_(anchor, t)] ** 2).sum(axis=0)) / len(anchor)
    l = M[np.ix_(low, t)].mean(axis=0)
    sl = np.sqrt((E[np.ix_(low, t)] ** 2).sum(axis=0)) / len(low)
    r = l / a
    sr = np.sqrt((sl / a) ** 2 + (l * sa / a ** 2) ** 2)
    if not np.all(sr > 0):
        return None
    beta, se = _wls(np.vstack([np.ones_like(c), c, tau]).T, r, sr)
    t_c, t_time = float(beta[1] / se[1]), float(beta[2] / se[2])
    peak = int(np.argmax(c))
    slopes = []
    for side in (slice(0, peak + 1), slice(peak, None)):
        if len(c[side]) >= 6:
            b_, s_ = _wls(np.vstack([np.ones_like(c[side]), c[side]]).T, r[side], sr[side])
            slopes.append((b_[1] / b_[0], s_[1] / abs(b_[0])))
    rise_fall_z = float('nan')
    if len(slopes) == 2:
        rise_fall_z = float((slopes[0][0] - slopes[1][0]) / np.hypot(slopes[0][1], slopes[1][1]))
    follows_c = abs(t_time) < T_TIME_MAX and not abs(np.nan_to_num(rise_fall_z)) >= RISE_FALL_MAX
    verdict = 'loop' if not follows_c else 'c-function' if abs(t_c) >= T_C_MIN else 'none'
    return dict(verdict=verdict, t_c=t_c, t_time=t_time, rise_fall_z=rise_fall_z, b=float(beta[1] / beta[0]), rg=rg, n_frames=int(len(t)))


def rg_against_c(qv, M, E, window):
    """The apparent Rg of the frames of a peak, binned by concentration (both flanks pooled), with the value extrapolated to c = 0.

    Use when: you want to see directly how the Rg depends on the concentration inside a peak (molass-library#476).

    Returns ``None`` when the regions cannot be had, else a dict: ``bins`` (list of ``dict(c, rg, n_frames)``), ``slope`` (A per unit c) and
    ``rg_dilute`` (A at c = 0; ``None`` with fewer than 3 bins). Each bin is a Guinier fit from the lowest q (``q*Rg < 1.3``); ``c`` is the
    anchor intensity relative to the apex. The extrapolation is noisy and has no error estimate.
    """
    from molass.Guinier.RgConventions import fixed_guinier_fit
    if E is None:
        return None
    qv, M, E = np.asarray(qv, float), np.asarray(M, float), np.asarray(E, float)
    found = _regions(qv, M, E, window)
    if found is None:
        return None
    cols, rg0, _low, anchor = found
    a = M[np.ix_(anchor, cols)].mean(axis=0)
    c = a / a.max()
    bins = []
    for lo, hi in C_BINS:
        m = (c >= lo) & (c < hi)
        if m.sum() < MIN_BIN_FRAMES:
            continue
        rg = fixed_guinier_fit(qv, M[:, cols[m]].mean(axis=1), rg0=rg0)['Rg']
        if np.isfinite(rg):
            bins.append(dict(c=float(c[m].mean()), rg=float(rg), n_frames=int(m.sum())))
    slope = dilute = None
    if len(bins) >= 3:
        slope, dilute = (float(v) for v in np.polyfit([b['c'] for b in bins], [b['rg'] for b in bins], 1))
    return dict(bins=bins, slope=slope, rg_dilute=dilute)
