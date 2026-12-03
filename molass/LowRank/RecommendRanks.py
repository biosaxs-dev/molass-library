"""Per-component rank recommendation (molass-library#434): is the interparticle (rank 2) correction supported for a component?

Two rules, combined into three levels per component (molass-researcher ``experiments/70_guinier_extensibility/``, README 71c-71x):

* **rule M** (matched filter of the c^2 structure factor). Model ``M(q, t) = A(q) [c + r(q) c^2]``, ``r(q) = -K phi(q D) + b`` with ``phi`` the form factor of
  the excluded-volume sphere of diameter ``D``. The joint least squares of ``M`` on ``[1, c_1..c_n, c_1^2..c_n^2]`` over the frames of the peaks gives
  ``r_k = B_k / A_k`` with its standard deviation propagated from the stated errors; ``r_k`` is binned (12 log-q bins) and fitted over ``D``; the significance is
  the decrease of chi^2 against the constant ``b`` alone (``delta_chi2``). The constant column of the least squares is essential: without it a baseline offset
  looks like a low-q depression.
* **rule R1** (the Guinier-region rule): ``F2 = 100 (D2 - D1) > 0.5`` points and the Guinier Rg rises by more than 2 %, ``D`` being the mean departure of
  ln I below q Rg 0.7 from the line fitted in q Rg 0.7-1.2 (constant 1 % relative weights), rank 1 against rank 2 of the same component, components in order of
  prominence with the ranks already decided by R1 fixed.

Levels: ``'recommended'`` (M fires), ``'possible'`` (R1 fires, M does not; check for overlap or other artefacts), ``'rank 1'``, ``'undetermined'`` (the Guinier
Rg needed for the size guard is missing and R1 does not fire).

Limits: ``delta_chi2`` contains only the stated random errors (optimistic on real data); the thresholds were fixed on simulations (Rg 24.5 and 35 A) and checked on
three real data sets; M assumes a sphere form factor.
"""
import io
import contextlib
import warnings

import numpy as np

REF_LO, REF_HI = 0.7, 1.2          # reference window of the Guinier line, in q Rg
F2_MIN, DRG_MIN = 0.5, 2.0          # R1: points, percent
T_MIN = 100.0                       # M: delta chi^2
D_OVER_2R = (0.6, 6.0)              # M: allowed range of the fitted diameter over the hard-core diameter 2R
D_MAX = 550.0                       # M: largest accepted diameter [A] (the grid edge is 600)
FRAME_FRACTION = 0.3                # frames where the sum of the component curves is at least this fraction of its maximum
BIN_EDGES = np.geomspace(0.0095, 0.1, 13)
D_GRID = np.arange(30.0, 601.0, 5.0)

LEVELS = ('recommended', 'possible', 'rank 1', 'undetermined')
SENTENCES = {
    'recommended': "rank 2 recommended: the low-q depression follows c^2 with a physical correlation length",
    'possible': "rank 2 possible, check for overlap or other artefacts: the Guinier-region rule fires, the matched filter does not",
    'rank 1': "rank 1: no support for an interparticle effect",
    'undetermined': "undetermined: the Guinier Rg needed for the size guard is missing",
}


def _form_factor(q, diameter):
    x = np.maximum(np.asarray(q, dtype=float) * diameter, 1e-6)
    return 3 * (np.sin(x) - x * np.cos(x)) / x ** 3


def guinier_depth_details(q, I):
    """The Guinier-region line and departure of a profile (the details behind :func:`guinier_depth`; also used by ``Decomposition.plot_guinier_extensibility``).

    Returns ``None`` if undefined, else a dict ``Rg``, ``D``, ``slope``, ``intercept`` (the line ``ln I = intercept + slope q^2`` fitted in q Rg 0.7-1.2) and, for the
    points with a positive finite intensity: ``q``, ``lnI``, ``ref`` (the reference window) and ``low`` (below q Rg 0.7) masks."""
    q, I = np.asarray(q, dtype=float), np.asarray(I, dtype=float)
    m = (I > 0) & np.isfinite(I)
    x, y = q[m] ** 2, np.log(I[m])
    qm = q[m]
    rg = 30.0
    for _ in range(8):
        ref = (qm * rg >= REF_LO) & (qm * rg <= REF_HI)
        if ref.sum() < 6:
            return None
        slope, icpt = np.polyfit(x[ref], y[ref], 1)
        if slope >= 0:
            return None
        rg = float(np.sqrt(-3 * slope))
    ref = (qm * rg >= REF_LO) & (qm * rg <= REF_HI)
    low = qm * rg < REF_LO
    if ref.sum() < 6 or low.sum() < 5:
        return None
    return dict(Rg=rg, D=float(np.mean(y[low] - (icpt + slope * x[low]))), slope=float(slope), intercept=float(icpt), q=qm, lnI=y, ref=ref, low=low)


def guinier_depth(q, I):
    """(Rg, D) of a profile: line fitted in q Rg 0.7-1.2 (Rg iterated), D = mean departure of ln I below q Rg 0.7 (constant weights). ``None`` if undefined."""
    d = guinier_depth_details(q, I)
    return None if d is None else (d['Rg'], d['D'])


def c2_ratios(M, E, curves, frames, constant=True):
    """``r_k = B_k / A_k`` and its standard deviation (delta method, stated errors independent) from the joint least squares of ``M[:, frames]`` on
    ``[c_k, c_k^2]`` (plus a constant column). ``curves``: (n, n_frames). Returns two arrays (n, n_q)."""
    c = np.asarray(curves, dtype=float)[:, frames]
    n = c.shape[0]
    X = np.vstack([c, c ** 2] + ([np.ones((1, c.shape[1]))] if constant else [])).T
    P = np.linalg.pinv(X)
    coef = M[:, frames] @ P.T
    var = np.einsum("af,qf,bf->qab", P, np.asarray(E, dtype=float)[:, frames] ** 2, P)
    r, s = np.empty((n, M.shape[0])), np.empty((n, M.shape[0]))
    for k in range(n):
        A, B = coef[:, k], coef[:, n + k]
        r[k] = B / A
        v = var[:, n + k, n + k] + r[k] ** 2 * var[:, k, k] - 2 * r[k] * var[:, k, n + k]
        s[k] = np.sqrt(np.maximum(v, 0)) / np.abs(A)
    return r, s


def _bins(q, r, s):
    xs, ys, ss = [], [], []
    for lo, hi in zip(BIN_EDGES[:-1], BIN_EDGES[1:]):
        m = (q >= lo) & (q < hi) & np.isfinite(r) & np.isfinite(s) & (s > 0)
        if m.sum() >= 2:
            xs.append(float(np.exp(np.mean(np.log(q[m])))))
            ys.append(float(np.mean(r[m])))
            ss.append(float(np.sqrt(np.sum(s[m] ** 2)) / m.sum()))
    return np.array(xs), np.array(ys), np.array(ss)


def _fit_depression(x, y, sigma):
    """Weighted fit of ``y = K G(x, D) + b``, ``G = -phi(x D)``, K >= 0 over the D grid; returns (K, D, b, delta_chi2) or None."""
    w = 1.0 / np.maximum(sigma, 1e-12) ** 2
    G = -_form_factor(x[None, :], D_GRID[:, None])
    gbar = (G * w).sum(axis=1) / w.sum()
    ybar = float((y * w).sum() / w.sum())
    gc = G - gbar[:, None]
    var = (w * gc ** 2).sum(axis=1)
    cross = (w * gc * (y - ybar)).sum(axis=1)
    K = cross / np.where(var > 0, var, np.nan)
    gain = np.where(np.isfinite(K) & (K >= 0), K * cross, -np.inf)
    i = int(np.argmax(gain))
    if not np.isfinite(gain[i]):
        return None
    return float(K[i]), float(D_GRID[i]), float(ybar - K[i] * gbar[i]), float(gain[i])


def matched_filter(q, M, E, curves, k, frames=None, constant=True):
    """Rule-M statistic of component ``k``: dict (K, D, b, delta_chi2, Rg, two_r, D_over_2R) or ``None`` when the fit is not possible.
    ``curves`` (n, n_frames) are the component concentration curves (any scale); ``frames`` default: where their sum is at least 30 % of its maximum."""
    q, M, E = np.asarray(q, dtype=float), np.asarray(M, dtype=float), np.asarray(E, dtype=float)
    curves = np.asarray(curves, dtype=float)
    curves = curves / curves.max(axis=1, keepdims=True)
    if frames is None:
        total = curves.sum(axis=0)
        frames = np.where(total >= FRAME_FRACTION * total.max())[0]
    r, s = c2_ratios(M, E, curves, frames, constant)
    x, y, sig = _bins(q, r[k], s[k])
    if len(x) < 6:
        return None
    fit = _fit_depression(x, y, sig)
    if fit is None:
        return None
    A = np.abs(np.linalg.lstsq(curves[:, frames].T, M[:, frames].T, rcond=None)[0][k])
    gd = guinier_depth(q, A)
    two_r = None if gd is None else float(2 * np.sqrt(5 / 3) * gd[0])
    return {"K": fit[0], "D": fit[1], "b": fit[2], "delta_chi2": fit[3], "Rg": None if gd is None else gd[0], "two_r": two_r,
            "D_over_2R": None if two_r is None else fit[1] / two_r}


def rule_m(stat, t_min=T_MIN):
    """Rank 2 iff delta chi^2 > ``t_min``, 0.6 <= D / 2R <= 6 and D <= 550 A (False when the size guard cannot be evaluated)."""
    if stat is None or stat["two_r"] is None:
        return False
    return bool(stat["delta_chi2"] > t_min and D_OVER_2R[0] <= stat["D_over_2R"] <= D_OVER_2R[1] and stat["D"] <= D_MAX)


class RankRecommendation(dict):
    """``{component index: entry}``; each entry has ``level``, ``sentence``, ``K``, ``D``, ``D_over_2R``, ``delta_chi2``, ``F2``, ``dRg`` (None when not computed)."""

    @property
    def levels(self):
        return [self[k]['level'] for k in sorted(self)]

    @property
    def ranks(self):
        """Ranks to pass to ``update_xr_ranks``: 2 for 'recommended' only, 1 otherwise."""
        return [2 if self[k]['level'] == 'recommended' else 1 for k in sorted(self)]

    @property
    def ranks_with_possible(self):
        """Like ``ranks`` but 2 also for 'possible' (the Guinier-region rule fires, the matched filter does not; in the 71x benchmark 94 % of such runs were interacting)."""
        return [2 if self[k]['level'] in ('recommended', 'possible') else 1 for k in sorted(self)]

    def __repr__(self):
        lines = ["RankRecommendation (matched filter M, Guinier-region rule R1; molass-library#434)"]
        for k in sorted(self):
            e = self[k]
            part = [f"component {k + 1}: {e['level']}"]
            if e['delta_chi2'] is not None:
                part.append(f"delta_chi2 {e['delta_chi2']:.0f}")
            if e['D'] is not None:
                part.append(f"D {e['D']:.0f} A" + ("" if e['D_over_2R'] is None else f" ({e['D_over_2R']:.2f} x 2R)"))
            if e['F2'] is not None:
                part.append(f"F2 {e['F2']:+.1f}, dRg {e['dRg']:+.1f} %")
            lines.append("  " + "; ".join(part) + "\n    " + e['sentence'])
        return "\n".join(lines)


def _r1_sequence(decomp, n):
    """Rule R1 per component, most prominent first with the decided ranks fixed. Returns {k: (F2, dRg, supported)}; ``decomp`` is not changed (``get_xr_matrices(ranks=)``, molass-library#441)."""
    def profiles(ranks):
        with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _, C, P, _ = decomp.get_xr_matrices(ranks=list(ranks))
        return np.asarray(P, dtype=float), np.asarray(C, dtype=float)

    q = np.asarray(decomp.xr.qv, dtype=float)
    out, ranks = {}, [1] * n
    P1, C1 = profiles(ranks)
    order = [int(k) for k in np.argsort([P1[:10, k].mean() * C1[k].sum() for k in range(n)])[::-1]]
    for k in order:
        trial = list(ranks)
        trial[k] = 2
        try:
            d1, d2 = guinier_depth(q, profiles(ranks)[0][:, k]), guinier_depth(q, profiles(trial)[0][:, k])
        except Exception:
            d1 = d2 = None
        if d1 is None or d2 is None:
            out[k] = (None, None, False)
            continue
        f2, drg = 100 * (d2[1] - d1[1]), 100 * (d2[0] / d1[0] - 1)
        supported = bool(f2 > F2_MIN and drg > DRG_MIN)
        out[k] = (f2, drg, supported)
        ranks[k] = 2 if supported else 1
    return out


def recommend_ranks(decomp, with_r1=True, t_min=T_MIN):
    """Recommend, per component, whether the interparticle (rank 2) correction is supported (molass-library#434).

    The number of components is taken as given. Rule M is computed with the component curves of ``decomp`` and the stated errors ``decomp.xr.E``; rule R1 needs the
    library's rank-1 and rank-2 profiles of every component (about 5 s per component, cached per rank vector) through ``get_xr_matrices(ranks=)``, which does not change ``decomp``
    (molass-library#441). ``with_r1=False`` skips R1: the levels are then only 'recommended', 'rank 1' or 'undetermined'.

    Returns
    -------
    RankRecommendation
    """
    xr = decomp.xr
    if xr.E is None:
        raise ValueError("the rank recommendation needs the stated error xr.E, which is missing")
    n = decomp.num_components
    curves = np.array([np.asarray(c.get_xy()[1], dtype=float) for c in decomp.xr_ccurves])
    q, M, E = np.asarray(xr.qv, dtype=float), np.asarray(xr.M, dtype=float), np.asarray(xr.E, dtype=float)
    r1 = _r1_sequence(decomp, n) if with_r1 else {}
    result = RankRecommendation()
    for k in range(n):
        stat = matched_filter(q, M, E, curves, k)
        f2, drg, supported = r1.get(k, (None, None, False))
        if rule_m(stat, t_min):
            level = 'recommended'
        elif supported:
            level = 'possible'
        elif stat is None or stat["two_r"] is None:
            level = 'undetermined'
        else:
            level = 'rank 1'
        result[k] = {"level": level, "sentence": SENTENCES[level], "K": None if stat is None else stat["K"], "D": None if stat is None else stat["D"],
                     "D_over_2R": None if stat is None else stat["D_over_2R"], "delta_chi2": None if stat is None else stat["delta_chi2"], "F2": f2, "dRg": drg}
    return result
