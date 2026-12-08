"""
    SAXS.PrCurve.py

    P(r) of a scattering profile or of the components of a decomposition (molass-library#200): the indirect Fourier transform
    of the vendored DENSS ``Sasrec`` (Shannon channels, the same task as GNOM), which ``estimate_dmax`` already ran internally to
    find Dmax but did not return to the caller of the library.

        decomp.get_pr()                      # a list of PrCurve, one per component
        r, P, Perr, dmax = decomp.get_pr(component=0)
        curve = decomp.get_pr(0)             # curve.rg, curve.I0, curve.mwVp, curve.mwVc, curve.sasrec
"""
from dataclasses import dataclass

import numpy as np

MIN_POINTS = 20


@dataclass
class PrCurve:
    """The pair distance distribution of one profile.

    Unpacks as ``r, P, Perr, dmax = curve``.

    Attributes
    ----------
    r : numpy.ndarray
        Distances (Angstrom).
    P, Perr : numpy.ndarray
        ``P(r)`` and its error, on the scale DENSS gives them (they follow the scale of the profile that was transformed).
    dmax : float
        The maximum dimension used: estimated (DENSS ``estimate_dmax``) or the one given.
    rg, rgerr : float
        Radius of gyration from ``P(r)`` (not the Guinier value) and its error.
    I0, I0err : float
        The intensity at q = 0 from the transform and its error.
    mwVp, mwVc : float
        Molecular weight estimates (Da) from the Porod volume and the volume of correlation; they are only as good as the absolute scale
        and the q range of the profile (a component profile has an arbitrary scale: use them as ratios).
    sasrec : denss.core.Sasrec
        The full result of DENSS (``Ic``, ``qc``, ``Icerr``, ``mwVperr``, ...).
    component : int or None
        The component of the decomposition, if the curve came from one.
    """
    r: np.ndarray
    P: np.ndarray
    Perr: np.ndarray
    dmax: float
    rg: float
    rgerr: float
    I0: float
    I0err: float
    mwVp: float
    mwVc: float
    sasrec: object
    component: int = None

    def __iter__(self):
        return iter((self.r, self.P, self.Perr, self.dmax))

    def __repr__(self):
        where = "" if self.component is None else f"component={self.component}, "
        return f"PrCurve({where}dmax={self.dmax:.1f}, rg={self.rg:.2f}, I0={self.I0:.4g}, n_r={len(self.r)})"


def compute_pr(q, I, e, dmax=None, clean_up=True, component=None):
    """P(r) of the profile ``(q, I, e)``.

    Parameters
    ----------
    q, I, e : array-like
        The profile and its error. Points with a non-finite value or a non-positive error are dropped.
    dmax : float or None
        ``None``: estimate Dmax (DENSS ``estimate_dmax``, which can overestimate it for a sharp-edged shape: a sphere of Dmax 80 gave 116).
        A number: transform with that Dmax (no regularisation, as DENSS does after its estimate).
    clean_up : bool
        Let ``estimate_dmax`` clean the data first (default; only used when ``dmax`` is estimated).
    component : int or None
        Recorded in the result.

    Returns
    -------
    PrCurve
    """
    from molass.SAXS.denss.core import Sasrec, estimate_dmax as _estimate_dmax
    q, I, e = (np.asarray(v, dtype=float) for v in (q, I, e))
    ok = np.isfinite(q) & np.isfinite(I) & np.isfinite(e) & (e > 0) & (q > 0)
    if ok.sum() < MIN_POINTS:
        raise ValueError(f"P(r) needs at least {MIN_POINTS} points with a positive error; there are {int(ok.sum())}")
    Iq = np.array([q[ok], I[ok], e[ok]]).T
    if dmax is None:
        dmax, sasrec = _estimate_dmax(Iq, clean_up=clean_up)
    else:
        dmax = float(dmax)
        if not dmax > 0:
            raise ValueError(f"dmax must be positive, not {dmax!r}")
        sasrec = Sasrec(Iq, D=dmax, qc=None, alpha=0.0, extrapolate=True)
    return PrCurve(r=np.asarray(sasrec.r), P=np.asarray(sasrec.P), Perr=np.asarray(sasrec.Perr), dmax=float(dmax),
                   rg=float(sasrec.rg), rgerr=float(sasrec.rgerr), I0=float(sasrec.I0), I0err=float(sasrec.I0err),
                   mwVp=float(sasrec.mwVp), mwVc=float(sasrec.mwVc), sasrec=sasrec, component=component)
