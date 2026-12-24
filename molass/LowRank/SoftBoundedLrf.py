"""
    LowRank.SoftBoundedLrf.py

    Soft-bounded LRF: the Bounded LRF's envelope used as a soft, noise-weighted bound instead of a hard clip
    (molass-researcher experiments 65-66; notebook ``66d_envelope_prior``, where it was first called the envelope-prior LRF).

    **The bound.** To first order in the concentration, B(q)/A(q) = beta(q) n f(q), with f the Fourier transform of the Mayer function
    exp(-V(r)/kT) - 1 and beta(q) = <F>^2/<F^2> <= 1 for non-spherical particles. If the particles have a hard core of diameter sigma, f jumps at
    contact and integration by parts gives ``|f(q)| <= (4 pi / q^2) (sigma |jump| + ||h||_1)`` with ``h`` the smooth part of ``(r f)'``: whatever the soft
    part of the potential does, ``|B/A| <= K min(1, L 3 / (q sigma)^2)`` at every q (K: the low-q plateau; L about 2 covers the first S(q) peak and the c^3
    terms). It fails for an adhesive shell (decay 1/q) and for particles without a hard core (polymers, soft particles).

    **The estimator.** Per q the simple LRF (``M ~ A c + B c^2``, weights 1/E^2) gives ``r_hat = B/A`` with its propagated error ``s_r``. With the bound
    ``tau(q) = K min(1, L 3 / (q sigma)^2)`` as the size that B/A may have, the ratio is multiplied by the weight ``w = tau^2 / (tau^2 + s_r^2)``:
    ``r_post = w r_hat``. Where the data are sharper than the bound (``s_r << tau``, low q) ``w`` is about 1 and the plain quadratic correction is kept;
    where the noise is larger than the bound (high q) ``w`` is about 0 and the correction fades out; in between it is a blend by the noise (the form of a
    Wiener filter or of inverse-variance weighting). A hard clip (:mod:`molass.LowRank.BoundedLrf`) is the same bound applied as a threshold; this is the
    soft version. No switch point, no shape model of B(q), no sign constraint. A(q) is then solved with ``B/A = r_post`` fixed. (Bayesian reading: ``r_post``
    is the posterior mean of the ratio under a Gaussian prior ``N(0, tau^2)``.) K is the largest significant sliding-window mean of ``|r_hat|`` over the rows with q below ``k_window[1]`` (default 0.035; see :func:`estimate_envelope_K`),
    ``sigma = 2 sqrt(5/3) Rg`` with the Guinier Rg of the corrected profile of the first pass.

    **Concentration curve.** The curve ``c`` is the dominant error of every c^2 correction (K = 1.0 simulation: low-q error 0.215 with the library's XR curve, 0.006
    with the true curve), so by default the curve is refined first (:mod:`molass.LowRank.ConcentrationRefine`) and the matrix is denoised with a whitened SVD
    (:func:`molass.LowRank.LowRankInfo.get_weighted_denoised_data`).

    **Evidence and limits.** On 14 simulated cases (Pedersen shapes x hard-sphere, sticky, Yukawa and RPA interactions, stated noise) it was the only candidate without
    a catastrophic case (worst mid-q error 31 against 91-498), but with the true c it is not more accurate than the plain simple LRF at mid q (robustness, not
    accuracy); an adhesive shell beyond q about 0.08 is not corrected; strong effects (S - 1 = -0.5 at the peak) keep a truncation floor of 0.045-0.06 for every c^2 method.
    Validated on simulations only; real data other than SAMPLE3 were not used.

    **Diagnostics.** ``violation_fraction`` (the share of the band pi/R - 1.5 pi/R where the plain-fit ratio exceeds twice the envelope significantly) in 14 simulated
    cases (2 seeds each): 0.00-0.33 for hard spheres (Percus-Yevick, also anisotropic: 0.00), 0.09-0.54 for the sticky and Yukawa spheres, 1.00 for the cylinder
    with RPA, the Gaussian chain with RPA and the ellipsoid with a Yukawa tail; the warning threshold 0.4 is provisional
    (molass-researcher ``experiments/66_interaction_models/frozen_66e_violation.json``). A high value says the data are not described by a hard-core bound
    (adhesive or soft particles); it does not mean the result is wrong (the rods and the chain were corrected well at low and mid q).
"""
import warnings
import numpy as np

L_DEFAULT = 2.0
K_WINDOW = (0.0, 0.035)          # K is searched among the rows with q below the upper end (the effect can sit below 0.018: real SAMPLE3)
K_ROWS = 5                      # rows of the sliding window of the K estimate
K_SIGNIF = 3.0                  # a window counts only if |mean B/A| > K_SIGNIF standard errors
Q_MIN_WARN = 0.02               # warn when the lowest q used is above this (1/Angstrom)
K_MIN_WARN = 0.05               # K below this: no detectable interparticle term
BAND_FACTOR = 1.5               # the band b1 <= q < BAND_FACTOR b1 (b1 = pi/R) where the envelope violation is judged
VIOLATION_WARN = 0.4            # warn when more than this fraction of the band points exceeds twice the envelope significantly (provisional)


class SoftBoundedInfo(dict):
    """Per-component soft-bounded LRF diagnostic info (a ``dict``; the ``repr`` shows the scalars and the array shapes only).

    Fields: ``K``, ``sigma``, ``L``, ``rg_seed`` (the Rg of the first pass), ``cutoff_q`` (``pi / R``: where the envelope starts to decay),
    ``r_hat``, ``s_r``, ``tau``, ``r_post`` (arrays over q: the plain-fit ratio B/A, its error, the bound ``tau(q)``, the weighted ratio actually used),
    ``weight_mid`` (the mean weight ``tau^2 / (tau^2 + s_r^2)`` over the mid region 1.5 <= q Rg <= 3.5: 1 = all data, 0 = no correction),
    ``violation_fraction`` (the share of the band ``cutoff_q <= q < 1.5 cutoff_q`` where ``|r_hat| - 2 s_r > 2 tau``: the data exceed the hard-core envelope
    significantly, e.g. adhesive or soft particles; above the band the ratio of two small numbers is not reliable), ``c_refined`` (the refined concentration at peak 1 or ``None``), ``c_scale`` (the peak of the library's
    curve; the refined curve in its units is ``c_refined * c_scale``), ``refine`` (the dict of the refinement without the curve) and ``q_min_used``.

    **What ``K`` is** (checked in molass-library#450: hard spheres, Rg 33 A, K = 0.255 and 0.51, stated noise, 12 seeds, data from q = 0.0143). ``K`` is the largest
    significant window mean of ``|B/A|`` of the plain fit, a continuous number: it is **not quantised** (it scattered by 0.002 over the seeds, 0.1668-0.1733 for K = 0.255,
    which is why two decimals look the same) and the window was the lowest five rows in every run, so seed to seed ``K`` is stable. It is **not the model's ``K``**:
    at the lowest q of the data ``B/A = -K Phi(2 q R_eff)`` is already below ``K`` (0.198 for K = 0.255 in the window 0.0143-0.0226; the plain fit with the true curve
    gave 0.197, so the estimator itself is unbiased), and it inherits the error of the concentration curve that was used (0.167 here). When the noise is 4 times the stated
    one the curve refinement ends at a bound (``refine['at_bound']``, the finding ``refine_at_bound``) and ``K`` falls to 0.09: the offset depends on the noise level and is
    not part of the scatter that ``Pe`` reports. The fitted model strength is ``refine['K']`` (0.245-0.249 at the stated noise; not reliable when ``at_bound``).
    """
    _ARRAY_KEYS = ('r_hat', 's_r', 'tau', 'r_post', 'c_refined')

    def __repr__(self):
        parts = [f"{k}={self[k]:.4g}" for k in ('K', 'sigma', 'L', 'rg_seed', 'cutoff_q', 'weight_mid', 'violation_fraction') if k in self]
        for k in self._ARRAY_KEYS:
            if k in self and self[k] is not None:
                parts.append(f"{k}=<array {np.shape(self[k])}>")
        return f"SoftBoundedInfo({', '.join(parts)})"

    def findings(self):
        """What deserves a second look, as :class:`molass.LowRank.Findings.Finding` records (code, the library's text, a plain-language text, the part of the
        profile affected, a suggested check, the numbers); the texts of :meth:`warnings_list` are their ``text`` (molass-library#423)."""
        from molass.LowRank.Findings import Finding
        out = []
        ref = self.get('refine')
        if ref is not None and ref.get('at_bound'):
            out.append(Finding(
                code='refine_at_bound',
                text="the concentration refinement ended at a bound of its (hard-sphere) parameters: the effect is not hard-sphere-like or very weak; the refined curve may be unreliable",
                plain="The fit of the concentration curve ended at the edge of what a hard-sphere effect allows: the interparticle effect is either very weak or not "
                      "hard-sphere-like. The refined curve, and so the correction, may be unreliable.",
                region="all q (the correction rests on the refined curve)",
                check="Compare with Ranks = 1 and with refine_c=False (set_rank2_method('soft_bounded', refine_c=False)); if the Rg barely changes, the correction does not matter for it.",
                values=dict(at_bound=True)))
        if self['K'] < K_MIN_WARN:
            out.append(Finding(
                code='k_small',
                text=f"K = {self['K']:.3g} is small: no detectable interparticle term below q = {K_WINDOW[1]}; rank 2 may not be needed",
                plain=f"No interparticle term could be detected at low q (K = {self['K']:.2g}), so Ranks = 2 may not be needed.",
                region=f"low q (below {K_WINDOW[1]} 1/A)",
                check="Compare with Ranks = 1; use rank 1 if the profiles agree.",
                values=dict(K=float(self['K']), threshold=K_MIN_WARN)))
        if self['violation_fraction'] > VIOLATION_WARN:
            lo, hi = self['cutoff_q'], BAND_FACTOR * self['cutoff_q']
            out.append(Finding(
                code='violation',
                text=f"B/A exceeds twice the hard-core envelope significantly at {self['violation_fraction']:.0%} of the points in the band {lo:.3g} <= q < {hi:.3g}: "
                     f"adhesive or soft particles? the soft bound then removes real B(q)",
                plain=f"At mid q ({lo:.3g}-{hi:.3g} 1/A) the data show more interparticle signal than a particle with a hard core can have "
                      f"({self['violation_fraction']:.0%} of the points). The correction may be partly removed there instead of applied. Typical for sticky or "
                      f"flexible particles; in our simulations such cases were still corrected well at low and mid q.",
                region=f"mid q, {lo:.3g}-{hi:.3g} 1/A",
                check="Compare the Rg with and without Ranks = 2 (rank2_report shows both).",
                values=dict(violation_fraction=float(self['violation_fraction']), band=(float(lo), float(hi)), threshold=VIOLATION_WARN)))
        if self['q_min_used'] > Q_MIN_WARN:
            out.append(Finding(
                code='q_min_high',
                text=f"the lowest q used is {self['q_min_used']:.3g} 1/A (above {Q_MIN_WARN}): the trimming left little of the low-q region the correction acts on",
                plain=f"The lowest q used is {self['q_min_used']:.3g} 1/A: the trimming cut away much of the low-q region where the interparticle effect acts, "
                      f"so the correction has little to work on.",
                region="low q",
                check="Trim less at small angles (small_angle_limit) if the data allow.",
                values=dict(q_min_used=float(self['q_min_used']), threshold=Q_MIN_WARN)))
        return out

    def warnings_list(self):
        """The reasons (strings) why this result deserves a second look; the same texts are emitted as a ``UserWarning``."""
        return [f.text for f in self.findings()]


def simple_lrf_with_errors(M, E, c):
    """Per q weighted LS of ``M ~ A c + B c^2`` (weights 1/E^2): ``(A, B, var A, var B, cov AB)`` over q."""
    W = 1.0 / E ** 2
    c1, c2 = c, c ** 2
    s11 = np.sum(W * c1 ** 2, axis=1)
    s12 = np.sum(W * c1 * c2, axis=1)
    s22 = np.sum(W * c2 ** 2, axis=1)
    r1 = np.sum(W * M * c1, axis=1)
    r2 = np.sum(W * M * c2, axis=1)
    det = s11 * s22 - s12 ** 2
    A = (s22 * r1 - s12 * r2) / det
    B = (s11 * r2 - s12 * r1) / det
    return A, B, s22 / det, s11 / det, -s12 / det


def estimate_envelope_K(qv, r_hat, s_r, k_window=K_WINDOW, rule="peak"):
    """The plateau K of the envelope from the plain-fit ratio ``r_hat = B/A`` and its error ``s_r``.

    ``rule='peak'`` (default): the largest ``|mean r_hat|`` of a sliding window of ``K_ROWS`` consecutive rows (precision-weighted, rows with q below the upper end of
    ``k_window`` and above its lower end), among the windows whose mean is significant (``K_SIGNIF`` standard errors). The effect can sit at the lowest q:
    on the real SAMPLE3 B/A is -0.31 at q = 0.0075-0.010 and about +0.04 at 0.018-0.035; the mean over 0.018-0.035 (``rule='mean'``, the first version) is 0.04
    and removes the effect. If no window is significant, the mean ``|r_hat|`` over the window is used.
    """
    qv = np.asarray(qv, float)
    ok = np.isfinite(r_hat) & np.isfinite(s_r) & (s_r > 0)
    sel = np.flatnonzero((qv >= k_window[0]) & (qv < k_window[1]) & ok)
    if rule == "mean":
        sel_m = sel[qv[sel] >= 0.018] if (qv[sel] >= 0.018).sum() >= 3 else sel
        return float(np.mean(np.abs(r_hat[sel_m]))) if len(sel_m) else 0.0
    best = 0.0
    for i in range(0, max(0, len(sel) - K_ROWS + 1)):
        w = sel[i:i + K_ROWS]
        if w[-1] - w[0] != K_ROWS - 1:
            continue                                     # not consecutive rows
        wt = 1.0 / s_r[w] ** 2
        mean = float(np.sum(wt * r_hat[w]) / np.sum(wt))
        se = float(1.0 / np.sqrt(np.sum(wt)))
        if abs(mean) > K_SIGNIF * se:
            best = max(best, abs(mean))
    if best == 0.0 and len(sel):
        best = float(np.mean(np.abs(r_hat[sel[qv[sel] >= 0.018]]))) if (qv[sel] >= 0.018).any() else float(np.mean(np.abs(r_hat[sel])))
    return best


def soft_bounded_lrf(qv, M, M_denoised, E, c, rg_seed, L=L_DEFAULT, k_window=K_WINDOW, k_rule="peak"):
    """Soft-bounded LRF for one component on arrays.

    Parameters
    ----------
    qv : array, shape (n_q,)
    M : array, shape (n_q, n_frames)
        The matrix of the component (measured; other components removed). Used for the plain c^2 fit and its errors.
    M_denoised : array, shape (n_q, n_frames)
        The (whitened) rank-2 denoised matrix; A(q) is solved on it.
    E : array, shape (n_q, n_frames)
    c : array, shape (n_frames,)
        The concentration curve **at peak 1**.
    rg_seed : float
        Rg for ``sigma = 2 sqrt(5/3) Rg``.
    L, k_window, k_rule : float, (float, float), str
        ``k_window``: the q range in which K is searched; ``k_rule``: ``'peak'`` or ``'mean'`` (see :func:`estimate_envelope_K`).

    Returns
    -------
    dict
        ``A`` (at peak-1 scale of c), ``r_hat``, ``r_post``, ``tau``, ``s_r``, ``K``, ``sigma``.
    """
    A_s, B_s, vA, vB, cov = simple_lrf_with_errors(M, E, c)
    with np.errstate(divide="ignore", invalid="ignore"):
        r_hat = B_s / A_s
        s_r = np.sqrt(np.maximum(vB / A_s ** 2 + B_s ** 2 * vA / A_s ** 4 - 2 * B_s * cov / A_s ** 3, 1e-30))
    K = estimate_envelope_K(qv, r_hat, s_r, k_window, k_rule)
    sigma = 2 * np.sqrt(5 / 3) * rg_seed
    with np.errstate(divide="ignore", invalid="ignore"):
        tau = K * np.minimum(1.0, L * 3.0 / (qv * sigma) ** 2)
    w = tau ** 2 / (tau ** 2 + s_r ** 2)
    r_post = np.where(np.isfinite(r_hat) & np.isfinite(w), r_hat * w, 0.0)
    w = np.where(np.isfinite(r_hat) & np.isfinite(w), w, 0.0)
    W = 1.0 / E ** 2
    h = c[None, :] + r_post[:, None] * (c ** 2)[None, :]
    den = np.sum(W * h * h, axis=1)
    A = np.sum(W * M_denoised * h, axis=1) / den
    A_err = _propagated_error(M, E, c, A, h, den, r_hat, w, W)
    return dict(A=A, A_err=A_err, r_hat=r_hat, r_post=r_post, tau=tau, s_r=s_r, K=K, sigma=float(sigma))


def _propagated_error(M, E, c, A, h, den, r_hat, w, W):
    """The standard deviation of ``A`` from the stated error ``E``, linearising the estimator at the data (molass-library#448).

    ``A(q) = sum W M h / sum W h^2`` with ``h = c + r_post c^2`` and ``r_post = w r_hat``; ``r_hat = B/A`` of the plain c^2 fit is noisy too,
    so ``dA/dM = W h / sum W h^2 + (dA/dr_post) w d r_hat/dM``. ``w``, ``K`` and the curve ``c`` are taken as given. The denoising of
    ``M_denoised`` is treated as the identity.
    """
    c1, c2 = c, c ** 2
    s11, s12, s22 = np.sum(W * c1 ** 2, axis=1), np.sum(W * c1 * c2, axis=1), np.sum(W * c2 ** 2, axis=1)
    det = s11 * s22 - s12 ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        d_as = W * (s22[:, None] * c1 - s12[:, None] * c2) / det[:, None]
        d_bs = W * (s11[:, None] * c2 - s12[:, None] * c1) / det[:, None]
        a_s = np.sum(d_as * M, axis=1)
        d_r = (d_bs - r_hat[:, None] * d_as) / a_s[:, None]
    d_A_d_r = -A * np.sum(W * h * c2, axis=1) / den
    g = W * h / den[:, None] + (d_A_d_r * w)[:, None] * np.nan_to_num(d_r, posinf=0.0, neginf=0.0)
    return np.sqrt(np.sum(g ** 2 * E ** 2, axis=1))


def apply_soft_bounded_lrf(qv, M, E, C_full, P_full, ranks, seed_objects, refine_c=True, L=L_DEFAULT, k_window=K_WINDOW, k_rule="peak", warn=True, rg_fixed=None):
    """Apply the soft-bounded LRF to every rank-2 component (the counterpart of :func:`molass.LowRank.BoundedLrf.apply_bounded_lrf`).

    Parameters
    ----------
    qv : ndarray, shape (n_q,)
    M : ndarray, shape (n_q, n_frames)
        The measured matrix ``xr.M``.
    E : ndarray, shape (n_q, n_frames)
        The stated error ``xr.E`` (required).
    C_full : ndarray, shape (total_rank, n_frames)
        The elution curves including the c^2 rows (as in :func:`apply_bounded_lrf`).
    P_full : ndarray, shape (n_q, total_rank)
        The naive factorization ``M_ pinv(C_full)``, used to remove the other components from ``M`` in multi-component decompositions.
    ranks : list of int
    seed_objects : list
        Pre-computed RgEstimator objects (one per component) from the naive P; their Rg gives the start of the refinement range.
    refine_c : bool
        Refine the concentration curve first (default). ``False`` uses the library's curve.
    L, k_window, k_rule : see :func:`soft_bounded_lrf`.
    warn : bool
    rg_fixed : float or None
        Use this Rg for ``sigma`` and the cut-off instead of the Guinier Rg of the corrected first-pass profile (for a stress test of an Rg error; the library
        path never sets it). The seed Rg still sets the range of the concentration refinement.

    Returns
    -------
    P_truncated : ndarray, shape (n_q, num_components)
        The corrected A columns (in the units of the library's component curve ``C_full[k]``: ``M ~ A C_full[k]``).
    info : dict
        Keyed by component index; each value a :class:`SoftBoundedInfo`.
    """
    from molass.Guinier.RgEstimator import RgEstimator
    from molass.LowRank.ErrorPropagate import compute_propagated_error
    from molass.LowRank.LowRankInfo import get_weighted_denoised_data, check_component_curve
    from molass.LowRank.ConcentrationRefine import refine_concentration
    if E is None:
        raise ValueError("the soft-bounded LRF needs the stated error (xr.E is None)")
    qv = np.asarray(qv, float)
    M = np.asarray(M, float)
    E = np.asarray(E, float)
    num_components = len(ranks)
    P_out = P_full.copy()
    info = {}
    extra_col = num_components
    for k, r in enumerate(ranks):
        if r != 2:
            continue
        b_col = extra_col
        extra_col += 1
        rg0 = seed_objects[k].Rg
        if rg0 is None or not np.isfinite(rg0) or rg0 <= 0:
            continue
        Mk = M.copy()
        for col in range(P_full.shape[1]):
            if col != k and col != b_col:
                Mk = Mk - np.outer(P_full[:, col], C_full[col])
        c0 = np.asarray(C_full[k], float)
        check_component_curve(c0, k)
        scale = float(np.max(c0))
        Md2 = get_weighted_denoised_data(Mk, E, 2)
        refine_info, c_ref = None, c0 / scale
        if refine_c:
            q_fit_max = float(np.clip(1.5 * np.pi / (np.sqrt(5 / 3) * rg0), 0.06, 0.12))
            ref = refine_concentration(qv, Md2, E, c0, q_max=q_fit_max, q_min=0.018)
            c_ref = ref.pop("c")
            refine_info = ref
        C2 = np.array([c_ref, c_ref ** 2])
        P2 = Md2 @ np.linalg.pinv(C2)
        Pe2 = compute_propagated_error(Md2, P2[:, :1], E)
        rg = RgEstimator(np.array([qv, P2[:, 0], Pe2[:, 0]]).T).Rg
        if rg_fixed is not None:
            rg = float(rg_fixed)
        elif rg is None or not np.isfinite(rg) or rg <= 0:
            rg = rg0
        e = soft_bounded_lrf(qv, Mk, Md2, E, c_ref, float(rg), L=L, k_window=k_window, k_rule=k_rule)
        A = e["A"] / scale
        P_out[:, k] = A
        P_out[:, b_col] = e["r_post"] * A / scale             # M ~ A_ref c_ref + r A_ref c_ref^2 with c_ref = c0/scale: A = A_ref/scale, B = r A_ref/scale^2 = r A/scale
        b1 = np.pi / (np.sqrt(5 / 3) * rg)
        above = (qv >= b1) & (qv < BAND_FACTOR * b1) & np.isfinite(e["r_hat"])      # the band only: above it the ratio of two small numbers is not reliable
        with np.errstate(invalid="ignore"):
            viol = float(np.mean((np.abs(e["r_hat"][above]) - 2 * e["s_r"][above]) > 2 * e["tau"][above])) if above.any() else 0.0
        mid = (qv >= 1.5 / rg) & (qv < 3.5 / rg)
        w = e["tau"] ** 2 / (e["tau"] ** 2 + e["s_r"] ** 2)
        info[k] = SoftBoundedInfo(
            K=e["K"], sigma=e["sigma"], L=float(L), rg_seed=float(rg), cutoff_q=float(b1),
            r_hat=e["r_hat"], s_r=e["s_r"], tau=e["tau"], r_post=e["r_post"],
            weight_mid=float(np.mean(w[mid])) if mid.any() else float("nan"), violation_fraction=viol,
            c_refined=c_ref if refine_c else None, c_scale=scale, refine=refine_info, q_min_used=float(np.min(qv)), P_err=e["A_err"] / scale)
        reasons = info[k].warnings_list()
        if reasons and warn:
            warnings.warn(f"Soft-bounded LRF, component {k}: " + "; ".join(reasons) + " (see decomposition.soft_bounded_info)", UserWarning, stacklevel=2)
    return P_out[:, :num_components], info
