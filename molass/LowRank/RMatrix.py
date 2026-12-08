"""
    LowRank.RMatrix.py

    The R matrix of a decomposition as one call (molass-library#447).

    ``P_true = P_svd R``: the component profiles are written in the basis of the leading ``k`` left singular vectors of the data, and ``R``
    is the matrix of that change of basis. It measures how ambiguous a decomposition is: for SAMPLE1 (Q1, GRM) the singular values of ``R``
    are 1.72 / 0.23 / 0.005 (|det R| = 0.002), the components lie within 17 degrees of each other, and a profile stays non-negative only
    within about 19 degrees in the (u1, u2) plane (Supplementary Text S1 of the molass papers, which this function reproduces).

        r = decomp.get_r_matrix()
        r.R, r.S, r.Q            # R = Q S: S symmetric positive definite (scale and shear), Q orthogonal (rotation / reflection)
        r.singular_values, r.abs_det
        r.angles_deg             # between the components (from R^T R)
        r.nonnegativity_window_deg
        r.elution                # the same for the elution curves (V_k)

    **Conventions** (R is not unique to its definition; these are the defaults and the keywords that change them):

    * *Which matrix is decomposed*: ``M = xr.M`` (default), or with ``weighted=True`` the matrix whose every q row is divided by the median
      error of that row (the whitening of ``get_weighted_denoised_data``; the profiles are weighted the same way).
    * *Where the singular values go*: ``P_svd = U_k`` and ``C_svd = S_k V_k^T`` (default, as in S1: the SVD basis is the unit cube), or
      ``singular_values='split'``: ``P_svd = U_k S_k^(1/2)`` (the REGALS convention).
    * *Normalisation*: each component profile has unit length (R is defined up to a scale per column, the scale of the component), so the
      columns of R are the directions of the components in the SVD space.
    * *Signs*: a singular vector is defined up to its sign, and so is the sign of ``det R``: ``u1`` is oriented so that the profiles have positive
      coordinates on it (the sum of its inner products with the profiles is positive), ``u2``, ``u3`` ... so that the first component has a
      positive coordinate. **Only ``abs(det R)`` is meaningful.**
    * *Number of components*: ``k`` is the number of components, with the ranks of ``get_xr_matrices(ranks=...)``.

    ``outside_span`` is the length of the part of each (unit) profile that is not in the span of the ``k`` singular vectors (0 for an exact
    rank-k model: then ``P = U_k R`` holds exactly).
"""
from dataclasses import dataclass

import numpy as np

SIGN_CONVENTION = ("u1 is oriented so that the sum of its inner products with the unit profiles is positive; u2, u3, ... so that the first "
                   "component has a positive coordinate; only |det R| is meaningful")
SINGULAR_VALUES = ("left", "split")


def _polar(R):
    """``(S, Q)`` with ``R = Q S``, ``S`` symmetric positive semi-definite and ``Q`` orthogonal."""
    W, sigma, Vt = np.linalg.svd(R)
    return Vt.T @ np.diag(sigma) @ Vt, W @ Vt


def _angles(G, normalize=True):
    """Angles (degrees) between the columns whose Gram matrix is ``G``; without ``normalize`` the entries of ``G`` are taken as cosines (the columns
    are unit vectors: the unit profiles in the SVD basis, S1 of the papers)."""
    if not normalize:
        angles = np.degrees(np.arccos(np.clip(G, -1, 1)))
        np.fill_diagonal(angles, 0.0)               # a component makes no angle with itself (G_ii is 1 - outside_span^2, not 1)
        return angles
    norm = np.sqrt(np.outer(np.diag(G), np.diag(G)))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.degrees(np.arccos(np.clip(G / norm, -1, 1)))


def _plain(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, dict):
        return {k: _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    return value


@dataclass
class RMatrix:
    """The R matrix of a decomposition (see the module docstring for the conventions).

    Attributes
    ----------
    R : numpy.ndarray, shape (k, k)
        ``P_hat = P_svd R`` with unit-length component profiles ``P_hat`` (columns of ``R``: the components in the SVD basis).
    S, Q : numpy.ndarray
        The polar factors, ``R = Q S``: ``S`` symmetric positive semi-definite (scale and shear), ``Q`` orthogonal (rotation / reflection).
    singular_values : numpy.ndarray
        Of ``R``. ``abs_det`` : ``|det R|`` (the only meaningful determinant).
    singular_values_M : numpy.ndarray
        The leading singular values of the (weighted) data matrix (the first ``k + 4`` at most).
    U : numpy.ndarray, shape (n_q, k)
        The singular vectors with the sign convention applied.
    angles_deg : numpy.ndarray, shape (k, k)
        The angles between the components, from the inner products of the columns of ``R`` (for ``singular_values='left'`` the columns are unit
        vectors up to ``outside_span``; for ``'split'`` they are normalised); ``angles_to_u1_deg``: of each component to ``u1``.
    outside_span : numpy.ndarray
        Per component, the part of the unit profile outside the span of ``U``.
    nonnegativity_window_deg : dict or None
        ``{'strict': [lo, hi], 'tol_1pct': [lo, hi]}``: the angles (degrees, from ``u1``) in the (u1, u2) plane at which ``cos(phi) u1 + sin(phi) u2``
        is non-negative at every q (strictly; with a tolerance of 1 % of its maximum for the noise at high q); ``None`` for one component.
    component_angles_deg : numpy.ndarray
        The angle of each component in the (u1, u2) plane (to compare with the window).
    negative_entries : tuple
        ``(negative entries of P, entries of P)``.
    elution : dict or None
        The dual picture: the fitted elution curves (unit length) in the basis of the right singular vectors ``V_k = M^T U_k / s``: ``Q``
        (``R_elution``), ``S``, ``rotation``, ``singular_values``, ``abs_det``, ``angles_deg``, ``outside_span``.
    options : dict
        ``weighted``, ``singular_values``, ``k``, ``sign_convention``.
    """
    R: np.ndarray
    S: np.ndarray
    Q: np.ndarray
    singular_values: np.ndarray
    abs_det: float
    singular_values_M: np.ndarray
    U: np.ndarray
    angles_deg: np.ndarray
    angles_to_u1_deg: np.ndarray
    outside_span: np.ndarray
    nonnegativity_window_deg: object
    component_angles_deg: np.ndarray
    negative_entries: tuple
    elution: object
    options: dict

    def to_dict(self):
        """A JSON-ready dict of every field (arrays as lists)."""
        return _plain({name: getattr(self, name) for name in self.__dataclass_fields__})

    def __repr__(self):
        window = self.nonnegativity_window_deg
        text = (f"RMatrix(k={self.R.shape[0]}, singular values of R={np.array2string(self.singular_values, precision=3)}, "
                f"|det R|={self.abs_det:.3g}, max angle={np.nanmax(self.angles_deg):.1f} deg")
        if window is not None and window.get('strict') is not None:
            text += f", non-negativity window {window['strict'][0]:.1f}..{window['strict'][1]:.1f} deg"
        return text + ")"


def compute_r_matrix(M, P, C=None, E=None, weighted=False, singular_values="left"):
    """The :class:`RMatrix` of the component profiles ``P`` (n_q x k) of the data ``M`` (n_q x n_frames), on arrays.

    ``C`` (k x n_frames, the elution curves) adds the dual picture; ``E`` (like ``M``) is needed for ``weighted=True``.
    """
    if singular_values not in SINGULAR_VALUES:
        raise ValueError(f"singular_values must be one of {SINGULAR_VALUES}, not {singular_values!r}")
    M, P = np.asarray(M, dtype=float), np.asarray(P, dtype=float)
    k = P.shape[1]
    if M.shape[0] != P.shape[0]:
        raise ValueError(f"M has {M.shape[0]} rows (q) but the profiles have {P.shape[0]}")
    if k < 1 or k > min(M.shape):
        raise ValueError(f"the number of components k = {k} must be between 1 and {min(M.shape)}")
    if weighted:
        if E is None:
            raise ValueError("weighted=True needs the error E of the data")
        w = np.nanmedian(np.asarray(E, dtype=float), axis=1)
        good = np.isfinite(w) & (w > 0)
        if not good.any():
            raise ValueError("the error E has no positive entries")
        w = np.where(good, w, np.median(w[good]))
        Mw, Pw = M / w[:, None], P / w[:, None]
    else:
        Mw, Pw = M, P
    U, s, _ = np.linalg.svd(Mw, full_matrices=False)
    Uk = U[:, :k].copy()
    Ph = Pw / np.linalg.norm(Pw, axis=0)
    if (Uk[:, 0] @ Ph).sum() < 0:
        Uk[:, 0] *= -1
    for j in range(1, k):
        if Uk[:, j] @ Ph[:, 0] < 0:
            Uk[:, j] *= -1
    R = Uk.T @ Ph
    basis = Uk
    if singular_values == "split":
        scale = np.sqrt(s[:k])
        R = R / scale[:, None]
        basis = Uk * scale
    outside = np.linalg.norm(Ph - basis @ R, axis=0)
    S_, Q_ = _polar(R)
    # 'left': the columns of R are the unit profiles projected on span(U), so the entries of R^T R are cosines (what S1 of the papers reports); the
    # part of a profile outside the span (``outside_span``) makes that differ a little from the angle between the profiles themselves
    angles = _angles(R.T @ R, normalize=singular_values != "left")
    to_u1 = np.degrees(np.arccos(np.clip(R[0, :] if singular_values == "left" else R[0, :] / np.linalg.norm(R, axis=0), -1, 1)))

    window = None
    comp_angles = np.full(k, np.nan)
    if k >= 2:
        phis = np.radians(np.arange(-90, 90.001, 0.1))
        window = {}
        for name, tol in (("strict", 0.0), ("tol_1pct", 0.01)):
            ok = []
            for p in phis:
                v = np.cos(p) * Uk[:, 0] + np.sin(p) * Uk[:, 1]
                ok.append(v.min() >= -tol * np.abs(v).max())
            a = np.degrees(phis[np.array(ok)])
            window[name] = [float(a.min()), float(a.max())] if len(a) else None
        comp_angles = np.degrees(np.arctan2(Uk[:, 1] @ Ph, Uk[:, 0] @ Ph))

    elution = None
    if C is not None:
        C = np.asarray(C, dtype=float)
        Vk = Mw.T @ Uk / s[:k]
        Ch = C.T / np.linalg.norm(C, axis=1)
        Qd = Vk.T @ Ch
        S_d, rot_d = _polar(Qd)
        elution = dict(Q=Qd, S=S_d, rotation=rot_d, singular_values=np.linalg.svd(Qd, compute_uv=False), abs_det=float(abs(np.linalg.det(Qd))),
                       angles_deg=_angles(Qd.T @ Qd), outside_span=np.linalg.norm(Ch - Vk @ Qd, axis=0))

    return RMatrix(R=R, S=S_, Q=Q_, singular_values=np.linalg.svd(R, compute_uv=False), abs_det=float(abs(np.linalg.det(R))),
                   singular_values_M=s[:k + 4].copy(), U=Uk, angles_deg=angles, angles_to_u1_deg=to_u1, outside_span=outside,
                   nonnegativity_window_deg=window, component_angles_deg=comp_angles, negative_entries=(int((P < 0).sum()), int(P.size)),
                   elution=elution, options=dict(weighted=bool(weighted), singular_values=singular_values, k=k, sign_convention=SIGN_CONVENTION))
