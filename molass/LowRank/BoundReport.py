"""
    LowRank.BoundReport
    ===================

    Which parameters of a result sit on a bound that the library itself sets, and what the data say about it
    (molass-library#462; principle P4 of ``Copilot/DEFAULTS_PRINCIPLES.md``: feedback, not verdict).

    Only the bounds that the code knows are checked, and only for the XR elution curves of an EGH or EDM
    result:

    * EGH ``tau`` of a component that may not front (``fronting_flags``): the bound is ``tau >= 0``;
    * EDM ``b`` of a component that may not front: pinned at 0 (``tailing_b='zero'``);
    * EDM ``c_inj`` on the floor ``cinj_min`` (quick stage default 0.05) and the shared ``e`` on the edge of
      the quick-stage range (0.2, 0.85).

    For a component that may not front the report adds what the data remainder in its window wants: the
    observed XR curve minus the other components, fitted with an EGH whose ``tau`` is free and with
    ``tau >= 0`` (the freedom the model has). A remainder with ``tau / sigma`` below the fronting threshold
    is the case of molass-researcher experiment 79: a second component that could not front.
"""
import numpy as np

REL_TOL = 1e-3          # within this fraction of sigma (or of the value) of the bound
CINJ_FLOOR = 0.05
E_RANGE = (0.2, 0.85)


def _egh(x, h, mu, s, t):
    d = 2 * s * s + t * (x - mu)
    y = np.zeros_like(x, dtype=float)
    ok = d > 1e-9
    y[ok] = h * np.exp(-((x[ok] - mu) ** 2) / d[ok])
    return y


def _fit(x, y, h0, mu0, s0, positive):
    from scipy.optimize import least_squares
    best = None
    for t0 in (-s0, 0.0, s0):
        p0 = [h0, mu0, s0, max(t0, 0.0) if positive else t0]
        lo = [0, x[0], 1e-3, 0.0 if positive else -np.inf]
        hi = [np.inf, x[-1], np.inf, np.inf]
        try:
            r = least_squares(lambda p: _egh(x, *p) - y, p0, bounds=(lo, hi))
        except Exception:
            continue
        if best is None or r.cost < best.cost:
            best = r
    if best is None:
        return None
    h, mu, s, t = [float(v) for v in best.x]
    return {"tau_over_sigma": t / s, "residual": float(np.linalg.norm(_egh(x, *best.x) - y) / max(np.linalg.norm(y), 1e-300))}


def remainder_fit(icurve, ccurves, k):
    """Fit data minus the other components in the window of component ``k`` with a free-tau and a tau >= 0 EGH.

    Returns ``{'free': {...}, 'tau_ge_0': {...}, 'window': (lo, hi)}`` or ``None`` when it cannot be done."""
    x, y = [np.asarray(v, dtype=float) for v in icurve.get_xy()]
    cx, cy = [np.asarray(v, dtype=float) for v in ccurves[k].get_xy()]
    mu = float(cx[np.argmax(cy)])
    total = np.zeros_like(y)
    for j, c in enumerate(ccurves):
        if j != k:
            total += np.interp(x, *[np.asarray(v, dtype=float) for v in c.get_xy()])
    area = cy.sum()
    sigma = float(np.sqrt(max(np.sum(cy * (cx - mu) ** 2) / area, 1e-12))) if area > 0 else 10.0
    lo, hi = mu - 1.8 * sigma, mu + 3.5 * sigma
    m = (x >= lo) & (x <= hi)
    if m.sum() < 12:
        return None
    rem = (y - total)[m]
    if not np.any(rem > 0):
        return None
    free = _fit(x[m], rem, float(rem.max()), mu, sigma, False)
    pos = _fit(x[m], rem, float(rem.max()), mu, sigma, True)
    if free is None or pos is None:
        return None
    return {"free": free, "tau_ge_0": pos, "window": (float(lo), float(hi))}


class BoundReport:
    """The parameters on a bound, one dict per entry (``component``, ``parameter``, ``value``, ``bound``, ``rule``, ``hint``)."""

    def __init__(self, entries):
        self.entries = list(entries)

    def __bool__(self):
        return bool(self.entries)

    def __len__(self):
        return len(self.entries)

    def lines(self):
        out = []
        for e in self.entries:
            where = "shared" if e['component'] is None else f"component {e['component']}"
            line = f"{where}: {e['parameter']} = {e['value']:.4g} is on its bound {e['bound']} ({e['rule']})"
            if e.get('hint'):
                line += "; " + e['hint']
            out.append(line)
        return out

    def __str__(self):
        return "\n".join(self.lines()) if self.entries else "no parameter on a bound that the library sets"

    __repr__ = __str__


def bound_report(decomposition, fronting_flags=None):
    """Report the parameters of ``decomposition`` that sit on a bound the library sets (see the module docstring).

    ``fronting_flags``: one bool per component (``True``: may front); default the flags the decomposition
    carries, else the policy's own (:func:`molass.Rigorous.FrontingPolicy.resolve_fronting`)."""
    from molass.Rigorous.FrontingPolicy import resolve_fronting, FRONTING_THRESHOLD
    ccs = list(decomposition.xr_ccurves)
    model = ccs[0].model
    if model not in ('egh', 'edm'):
        return BoundReport([])
    flags = fronting_flags
    if flags is None:
        flags = resolve_fronting(decomposition, None)
    flags = [True] * len(ccs) if flags is None else [bool(v) for v in flags]
    entries = []

    def hint(k):
        try:
            r = remainder_fit(decomposition.xr_icurve, ccs, k)
        except Exception:
            return None
        if r is None:
            return None
        f, p = r['free'], r['tau_ge_0']
        text = (f"the data remainder in frames {r['window'][0]:.0f}-{r['window'][1]:.0f} has tau/sigma {f['tau_over_sigma']:.2f} "
                f"(residual {f['residual']:.3f} with free tau, {p['residual']:.3f} with tau >= 0)")
        if f['tau_over_sigma'] < FRONTING_THRESHOLD and f['residual'] < 0.9 * p['residual']:
            text += ": it wants to front (fronting='allow' for this component)"
        return text

    for k, cc in enumerate(ccs):
        params = [float(v) for v in cc.get_params()]
        if model == 'egh':
            _h, _mu, sigma, tau = params[:4]
            if not flags[k] and abs(tau) <= REL_TOL * max(abs(sigma), 1e-12):
                entries.append({"component": k + 1, "parameter": "tau", "value": tau, "bound": 0.0,
                                "rule": "fronting not allowed for this component (tau >= 0)", "hint": hint(k)})
        else:
            t0, u, a, b, e, Dz, cinj = params[:7]
            if not flags[k] and abs(b) <= 1e-9:
                entries.append({"component": k + 1, "parameter": "b", "value": b, "bound": 0.0,
                                "rule": "fronting not allowed for this component (b pinned at 0)", "hint": hint(k)})
            if cinj <= CINJ_FLOOR * (1 + REL_TOL):
                entries.append({"component": k + 1, "parameter": "c_inj", "value": cinj, "bound": CINJ_FLOOR,
                                "rule": "floor cinj_min of the quick stage; a component at the floor has collapsed", "hint": None})
            if k == 0 and (abs(e - E_RANGE[0]) <= REL_TOL * E_RANGE[0] or abs(e - E_RANGE[1]) <= REL_TOL * E_RANGE[1]):
                entries.append({"component": None, "parameter": "e", "value": e, "bound": E_RANGE[0] if abs(e - E_RANGE[0]) < abs(e - E_RANGE[1]) else E_RANGE[1],
                                "rule": "edge of the quick-stage range (0.2, 0.85)", "hint": None})
    return BoundReport(entries)
