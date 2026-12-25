"""
    LowRank.SecondDirection.py

    ``decomposition.second_direction_report()`` (molass-library#417): what is the second direction of a rank-2 matrix? An interparticle effect (``M ~ A c + B c^2``, one
    species) and two overlapping species (``M ~ P1 c1 + P2 c2``) both give a rank-2 matrix with the same 2-dimensional subspace, so SRR, SCD and SNR2 cannot tell them
    apart. The difference is the structure inside the subspace: for an interparticle effect the second time row is exactly the square of the first. This module reads that
    structure from the data alone (no UV curve, no structure-factor model, no known concentration curve): an SVD of the row-whitened window and four indicators of the
    **time side** (molass-researcher experiment 67, ``experiments/67_second_direction/README.md``):

    * **SNR2**: is there a second direction above the noise? (the gate: below 3 nothing is read)
    * **closure** ``rho_min``: is there a time direction c(theta) in the 2-dimensional time subspace whose square also lies in it? (small for a c^2 term)
    * **CEF**: the share of the extra direction explained by the c^2 row of the first singular vector (near 1 for a c^2 term)
    * **parity**: the odd part (about the apex) of the extra time direction, minus that of c^2 (about 0 for a c^2 term, large for a shifted second species)
    * **hysteresis**: chi^2/dof of the profile difference between the rising and the falling side at equal concentration (about 1 for a c^2 term; the concentration axis is
      the first singular vector: a UV curve through the mapping is not usable, an offset of 2 frames already gives chi^2/dof 30-100)

    and a **baseline-direction flag** (SNR3 and the distance of the flat vector 1/e(q) from the top-2 / top-3 subspace): a flat additive error is a second direction with no
    c^2 structure and makes every time-side value read "not a c^2 term".

    The report shows the evidence and, on top of it, one plain verdict (:func:`second_direction_verdict`, molass-library#424): ``'none'`` (no second direction above the noise: no evidence
    either way, not "no effect"), ``'baseline'`` (a baseline-like direction: undetermined), ``'c2'`` (consistent with a pure c^2 term), ``'unclear'`` or ``'not_c2'``. The verdict uses SNR2, the
    baseline flag, CEF and closure; its thresholds come from simulated truths (molass-researcher experiment 68: in those cases a c^2 truth was read ``'c2'`` in 97-100 % of runs with SNR2 above the gate,
    and no c^2 truth was read ``'not_c2'``). Later simulated c^2 cases did read ``'not_c2'``, and shifted species were often missed, depending on the frame window (experiment 102, molass-library#497).
    The verdict is not validated on real data with a known answer. The reference ranges are simulated values (experiment 67, stage A, noise x1.0, 20 draws per truth, runs with SNR2 > 3; hard-sphere and soft
    interparticle truths, species with a shift, species with a width change, composition drift) and are **provisional**: they are for orientation, not thresholds, and they were
    obtained at SNR2 of 8 and more. SAMPLE3 is a real-data example, not a known-truth validation. **Not covered**: a monomer-dimer equilibrium has the same c^2 time structure
    and reads like an interparticle effect on the time side (the verdict says ``'c2'``: an interparticle effect *or an association*); the q side (where in q the extra signal sits) is left out because it was not robust to the region edges
    (molass-researcher#15).
"""
import numpy as np

Q_HI = 0.25                  # the window is q < Q_HI (1/Angstrom); the trimming has already removed the lowest q
FRAME_FRAC = 0.05            # default frames: above this fraction of the peak of the summed intensity
SNR2_GATE = 3.0              # below this, every indicator sits at its noise value (closure 0.24, CEF 0.4 for no second direction): nothing is read
HYST_LEVELS = (0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)
HYST_Q = (0.01, 0.12)
BASELINE_LIKELY = 0.15       # d3 (or d2) below this: the flat vector is in the subspace (a ramp of 0.5 % of I0 gives 0.06-0.09)
BASELINE_POSSIBLE = 0.45     # below this: possible (0.1 % of I0 gives 0.3-0.4; the chain and cylinder without a ramp 0.5-0.7)
VERDICT_C2_CEF = 0.93        # the plain verdict (molass-library#424; molass-researcher experiment 68): c2 when CEF >= this and closure <= VERDICT_C2_CLOSURE
VERDICT_C2_CLOSURE = 0.06
VERDICT_NOT_CEF = 0.80       # not_c2 when CEF < this or closure > VERDICT_NOT_CLOSURE; in between: unclear
VERDICT_NOT_CLOSURE = 0.10

VERDICT_HEADLINES = {
    'none': "no second direction above the noise",
    'baseline': "a baseline-like direction is present: undetermined",
    'c2': "the extra signal behaves like a c^2 term (concentration dependent, one species)",
    'unclear': "the extra signal is only partly a c^2 term",
    'not_c2': "the extra signal is not a c^2 term",
}
VERDICT_MEANINGS = {
    'none': "No evidence either way: a weak concentration-dependent effect would stay below the noise.",
    'baseline': "A flat additive error looks like a second direction and makes any reading unreliable. Correct the baseline first, then look again.",
    'c2': "Consistent with an interparticle effect (or an association) of one species at high concentration. Not proof: a monomer-dimer equilibrium looks the same.",
    'unclear': "A mixture, a change of peak width between species, or a small baseline error can give this. Read the numbers and the elution curves.",
    'not_c2': "More likely a second species, a change of composition across the peak, or aggregation; the interparticle correction (Ranks = 2) is not expected to help.",
}


def second_direction_verdict(snr2, baseline_flag, cef, closure):
    """The plain verdict of the second-direction numbers: ``'none'``, ``'baseline'``, ``'c2'``, ``'unclear'`` or ``'not_c2'``.

    Checked in this order: SNR2 not above ``SNR2_GATE`` -> ``'none'`` (nothing is read); baseline flag ``'likely'`` -> ``'baseline'``;
    CEF >= ``VERDICT_C2_CEF`` and closure <= ``VERDICT_C2_CLOSURE`` -> ``'c2'``; CEF < ``VERDICT_NOT_CEF`` or closure > ``VERDICT_NOT_CLOSURE`` -> ``'not_c2'``;
    else ``'unclear'``. Parity and hysteresis are not used. ``cef`` and ``closure`` may be ``None`` only when SNR2 is below the gate.
    """
    if snr2 is None or not snr2 > SNR2_GATE or cef is None or closure is None:
        return 'none'
    if baseline_flag == 'likely':
        return 'baseline'
    if cef >= VERDICT_C2_CEF and closure <= VERDICT_C2_CLOSURE:
        return 'c2'
    if cef < VERDICT_NOT_CEF or closure > VERDICT_NOT_CLOSURE:
        return 'not_c2'
    return 'unclear'

REFERENCE = {   # indicator -> group -> (low, high): lowest 10 % to highest 90 % over the truths of the group (experiment 67 stage A, noise x1.0, SNR2 > 3)
    'closure_rho_min': {'interparticle': (0.006, 0.041), 'width-only species': (0.051, 0.056), 'shifted species': (0.195, 0.233), 'composition drift': (0.175, 0.178)},
    'cef': {'interparticle': (0.971, 0.998), 'width-only species': (0.84, 0.867), 'shifted species': (0.0006, 0.137), 'composition drift': (0.031, 0.033)},
    'parity': {'interparticle': (-0.010, 0.019), 'width-only species': (0.091, 0.106), 'shifted species': (0.718, 0.929), 'composition drift': (0.588, 0.596)},
    'hysteresis': {'interparticle': (0.95, 1.04), 'width-only species': (1.21, 1.74), 'shifted species': (1.78, 864.0), 'composition drift': (28.0, 29.3)},
}
LABELS = {'closure_rho_min': 'closure rho_min', 'cef': 'CEF', 'parity': 'parity (odd w - odd c^2)', 'hysteresis': 'hysteresis chi2/dof'}


def _window(qv, M, E, frames, q_max=Q_HI, q_min=None):
    qv, M, E = (np.asarray(x, dtype=float) for x in (qv, M, E))
    if frames is None:
        tot = M.sum(axis=0)
        idx = np.where(tot >= FRAME_FRAC * tot.max())[0]
        fr = np.arange(idx.min(), idx.max() + 1)
    else:
        fr = np.arange(int(frames[0]), int(frames[1]))
    e_row = np.median(E, axis=1)
    qm = (qv < q_max) & np.isfinite(e_row) & (e_row > 0)
    if q_min is not None:
        qm &= qv >= q_min
    if qm.sum() < 20 or len(fr) < 20:
        raise ValueError(f"the window is too small for the report ({int(qm.sum())} q rows in {q_min if q_min is not None else 'the lowest q'} <= q < {q_max}, {len(fr)} frames; at least 20 of each)")
    X = (M / e_row[:, None])[np.ix_(qm, fr)]
    U, s, Vt = np.linalg.svd(X, full_matrices=False)
    return dict(X=X, fr=fr, qm=qm, U=U, s=s, Vt=Vt, e_row=e_row, M=M, E=E, qv=qv)


def _noise_edge(s, X, k):
    """Noise variance per element of the whitened window from the singular values beyond k, and the bulk edge (sqrt(m) + sqrt(N))^2."""
    m, N = X.shape
    tail = float(np.sum(s[k:] ** 2) / ((m - k) * (N - k)))
    return tail, tail * (np.sqrt(m) + np.sqrt(N)) ** 2


def _closure(V):
    """rho_min, theta_hat (degrees) over the non-negative directions c(theta) = cos v1 + sin v2: the part of c^2 outside span(v1, v2)."""
    best, bt = np.inf, float('nan')
    for deg in np.arange(0.0, 180.0, 0.5):
        th = np.deg2rad(deg)
        c = np.cos(th) * V[:, 0] + np.sin(th) * V[:, 1]
        if c.sum() < 0:
            c = -c
        if c.min() < -0.02 * c.max():
            continue
        c2 = c ** 2
        rho = float(np.linalg.norm(c2 - V @ (V.T @ c2)) / np.linalg.norm(c2))
        if rho < best:
            best, bt = rho, float(deg)
    return best, bt


def _resid_energy(X, C):
    Q, _ = np.linalg.qr(C.T)
    return float(np.sum((X - (X @ Q) @ Q.T) ** 2))


def _odd_fraction(x, apex, h):
    seg = x[apex - h: apex + h + 1]
    odd = (seg - seg[::-1]) / 2
    return float(np.sum(odd ** 2) / max(np.sum(seg ** 2), 1e-30))


def _crossing(c, lv, rising, apex):
    rng = range(apex - 1, -1, -1) if rising else range(apex, len(c) - 1)
    for a in rng:
        lo, hi = (c[a], c[a + 1]) if rising else (c[a + 1], c[a])
        if lo <= lv <= hi and c[a + 1] != c[a]:
            return a, (lv - c[a]) / (c[a + 1] - c[a])
    return None


def _hysteresis(M, E, c, qrows):
    """Mean over the levels of chi^2/dof of the profile difference between the falling and the rising frame of equal c (profiles interpolated in time)."""
    c = np.asarray(c, float) / np.max(c)
    apex = int(np.argmax(c))
    out = []
    for lv in HYST_LEVELS:
        r, f = _crossing(c, lv, True, apex), _crossing(c, lv, False, apex)
        if r is None or f is None:
            continue
        prof, var = [], []
        for a, w in (r, f):
            prof.append((1 - w) * M[qrows, a] + w * M[qrows, a + 1])
            var.append((1 - w) ** 2 * E[qrows, a] ** 2 + w ** 2 * E[qrows, a + 1] ** 2)
        out.append(float(np.mean((prof[1] - prof[0]) ** 2 / (var[0] + var[1]))))
    return float(np.mean(out)) if out else float('nan')


class _CompositionChangeReport(dict):
    @property
    def flag(self):
        return self['flag']

    def __repr__(self):
        labels = {True: "composition change suspected", False: "not flagged", None: "inconclusive"}
        lines = [f"Composition change check (provisional): {labels[self['flag']]}",
                 f"  frames: {self['frames'][0]}-{self['frames'][1] - 1}"]
        for label in ('A', 'B'):
            item = self[label]
            value = f"{item['value']:.3g} (threshold > {item['threshold']:g})" if item['value'] is not None else item['reason']
            if label == 'A':
                value += f"; matched levels {len(item['levels'])}/{len(HYST_LEVELS)}"
            elif item['q_star'] is not None:
                if item['q_star'] >= 0.2:
                    value += f"; q_star {item['q_star']:.3g} 1/A"
                else:
                    value += f"; q {item['q_star']:.3g}-{item['q_max']:.2f} 1/A, {item['n_q']} points"
            lines.append(f"  {label}: {value}")
        lines.append("  Assumes a correct baseline; baseline errors can cause false flags. "
                     "Validated only in limited complete-peak simulations, not on real data with known composition.")
        return "\n".join(lines)


def _composition_change_report(qv, M, E, rg1):
    """A and B of molass-researcher experiment 103 on the 5%-of-peak window."""
    qv, M, E = (np.asarray(a, dtype=float) for a in (qv, M, E))
    if qv.ndim != 1 or M.ndim != 2 or E.shape != M.shape or M.shape[0] != qv.size:
        raise ValueError("qv must be a vector and M and E must be matching q-by-frame matrices")
    if not np.all(np.isfinite(qv)) or not np.all(np.isfinite(M)) or not np.all(np.isfinite(E)) or np.any(E <= 0):
        raise ValueError("qv, M and E must be finite and E must be positive")
    w = _window(qv, M, E, None)
    fr = w['fr']
    v1 = w['Vt'][0] * (1 if w['Vt'][0].sum() >= 0 else -1)
    if not np.isfinite(v1.max()) or v1.max() <= 0:
        raise ValueError("the first singular vector cannot define the peak concentration")
    c = np.zeros(M.shape[1])
    c[fr] = v1 / v1.max()
    apex = int(np.argmax(c))

    low, mid = qv < 0.05, (qv >= 0.05) & (qv < 0.12)
    zs, levels = [], []
    a_reason = None
    if not low.any() or not mid.any():
        a_reason = "A unavailable: low-q or mid-q region has no points"
    else:
        for level in HYST_LEVELS:
            rising, falling = _crossing(c, level, True, apex), _crossing(c, level, False, apex)
            if rising is None or falling is None:
                continue
            ratios = []
            for index, weight in (rising, falling):
                prof = (1 - weight) * M[:, index] + weight * M[:, index + 1]
                var = (1 - weight) ** 2 * E[:, index] ** 2 + weight ** 2 * E[:, index + 1] ** 2
                lo, mi = prof[low].sum(), prof[mid].sum()
                if lo == 0 or mi == 0:
                    a_reason = "A unavailable: a low-q or mid-q intensity sum is zero"
                    break
                ratio = lo / mi
                ratios.append((ratio, ratio ** 2 * (var[low].sum() / lo ** 2 + var[mid].sum() / mi ** 2)))
            if a_reason:
                break
            variance = ratios[0][1] + ratios[1][1]
            if not np.isfinite(variance) or variance <= 0:
                a_reason = "A unavailable: ratio uncertainty is not positive and finite"
                break
            zs.append((ratios[1][0] - ratios[0][0]) / np.sqrt(variance))
            levels.append(level)
        if not zs and a_reason is None:
            a_reason = "A unavailable: no concentration levels are observed on both sides"
    a = None if a_reason else float(abs(np.mean(zs)))
    if a is not None and not np.isfinite(a):
        a, a_reason = None, "A unavailable: non-finite score"

    rg = None if rg1 is None or not np.isfinite(rg1) or rg1 <= 0 else float(rg1)
    q_star = None if rg is None else max(0.12, 2.9 / rg)
    b, b_reason, n_q = None, None, 0
    if q_star is None:
        b_reason = "B unavailable: rank-1 Rg is not positive and finite"
    elif q_star >= 0.2:
        b_reason = "B not applicable: q_star >= 0.2"
    else:
        q_indices = np.flatnonzero((qv >= q_star) & (qv < 0.25))
        n_q = len(q_indices)
        if not n_q:
            b_reason = "B unavailable: no q points in its window"
        else:
            X = np.stack((c[fr], c[fr] ** 2), axis=1)
            b_scores = []
            for i in q_indices:
                weights = 1.0 / E[i, fr] ** 2
                try:
                    cov = np.linalg.inv(X.T @ (X * weights[:, None]))
                except np.linalg.LinAlgError:
                    b_reason = "B unavailable: the concentration fit is singular"
                    break
                coef = (cov @ (X.T @ (weights * M[i, fr])))[1]
                if not np.isfinite(coef) or not np.isfinite(cov[1, 1]) or cov[1, 1] <= 0:
                    b_reason = "B unavailable: the coefficient or its variance is invalid"
                    break
                b_scores.append(coef ** 2 / cov[1, 1])
            if b_reason is None:
                b = float(np.mean(b_scores))
                if not np.isfinite(b):
                    b, b_reason = None, "B unavailable: non-finite score"
    a_flag = None if a is None else bool(a > 1.0)
    b_flag = None if b is None else bool(b > 2.5)
    if a_flag is True or b_flag is True:
        flag = True
    elif a is None or (b is None and not (q_star is not None and q_star >= 0.2)):
        flag = None
    else:
        flag = False
    return _CompositionChangeReport(
        flag=flag, A=dict(value=a, threshold=1.0, flag=a_flag, levels=levels, reason=a_reason),
        B=dict(value=b, threshold=2.5, flag=b_flag, q_star=q_star, q_max=0.25, n_q=n_q, reason=b_reason),
        rg1=rg, frames=(int(fr[0]), int(fr[-1]) + 1))


class SecondDirectionReport(dict):
    """The evidence of :func:`second_direction_report` (a ``dict``; the ``repr`` is a short text) and one plain verdict on top of it.

    Keys: ``verdict`` (``'none'``, ``'baseline'``, ``'c2'``, ``'unclear'`` or ``'not_c2'``, see :func:`second_direction_verdict`), ``snr2``, ``readable`` (SNR2 above the gate),
    ``window`` (``q_range``, ``frames``, ``n_rows``), ``baseline`` (``snr3``, ``d2``, ``d3``, ``flag``: ``'none'``, ``'possible'``
    or ``'likely'``, ``text``), ``time_side`` (indicator -> ``value``; empty when not readable), ``closure_theta``, ``reference`` (the provisional ranges per group) and ``notes``.
    ``headline`` and ``meaning`` are the plain wording of the verdict.
    """

    @property
    def verdict(self):
        return self['verdict']

    @property
    def headline(self):
        return VERDICT_HEADLINES[self['verdict']]

    @property
    def meaning(self):
        return VERDICT_MEANINGS[self['verdict']]

    def __repr__(self):
        w = self['window']
        lines = [f"second direction report (window: q {w['q_range'][0]:.4f}-{w['q_range'][1]:.4f} 1/A, {w['n_rows']} rows; frames {w['frames'][0]}-{w['frames'][1] - 1})",
                 f"  Verdict: {self.headline}", f"    {self.meaning}"]
        if self['verdict'] in ('c2', 'unclear', 'not_c2') and self['baseline']['flag'] == 'possible':
            lines.append("    A small baseline error cannot be excluded.")
        lines += [f"  SNR2 = {self['snr2']:.3g}" + ("" if self['readable'] else f": below {SNR2_GATE:g}, no second direction above the noise; nothing is read (every indicator sits at its noise value)"),
                  "  baseline direction: " + self['baseline']['text']]
        if self['readable']:
            lines.append("  time side (value | reference ranges: interparticle | width-only species | shifted species | composition drift):")
            for k, v in self['time_side'].items():
                ref = self['reference'][k]
                lines.append(f"    {LABELS[k]:<26}{v:>9.3g} | " + " | ".join(f"{lo:.3g} to {hi:.3g}" for lo, hi in (ref[g] for g in ref)))
            lines.append("  Reading guide (the numbers behind the verdict; the verdict uses CEF and closure): all four near the interparticle ranges: consistent with a pure c^2 term of one species "
                         "(an interparticle effect, or an association, which has the same time structure); away from them: another time profile (a second species, composition drift, "
                         "aggregation, a baseline error).")
        for n in self['notes']:
            lines.append("  note: " + n)
        return "\n".join(lines)


def second_direction_report(qv, M, E, frames=None, q_max=Q_HI, q_min=None):
    """What is the second direction of the matrix (one species around its peak)? See the module docstring.

    Parameters
    ----------
    qv : array, shape (n_q,)
    M : array, shape (n_q, n_frames)
        The (trimmed, baseline-corrected) intensities.
    E : array, shape (n_q, n_frames)
        The stated error (needed: every q row is divided by its median error before the SVD).
    frames : (start, stop) or None
        The frames of the peak (``start <= frame < stop``); ``None``: the frames above 5 % of the peak of the summed intensity.
    q_max : float
        The window is ``q < q_max`` (default ``Q_HI = 0.25``). The verdict thresholds were obtained at the default; the verdict can depend on it when a structure at high q
        (for example a drift in the last frames) is inside the window (molass-library#437), and a report with another ``q_max`` says so in its notes.
    q_min : float or None
        Optional lower limit of the window (``q >= q_min``); the trimming has already removed the lowest q.

    Returns
    -------
    SecondDirectionReport
    """
    if E is None:
        raise ValueError("the second-direction report needs the stated error (E is None)")
    w = _window(qv, M, E, frames, q_max, q_min)
    X, fr, qm, U, s, Vt, M, E, qv = (w[k] for k in ('X', 'fr', 'qm', 'U', 's', 'Vt', 'M', 'E', 'qv'))
    m_, N_ = X.shape
    if len(s) < 5:
        raise ValueError("the window is too small for the report")
    tail3, edge3 = _noise_edge(s, X, 3)
    snr2 = float(s[1] ** 2 / edge3)
    tail4, edge4 = _noise_edge(s, X, 4)
    snr3 = float(s[2] ** 2 / edge4)
    f = 1.0 / w['e_row'][qm]
    f = f / np.linalg.norm(f)
    d = {k: float(np.linalg.norm(f - U[:, :k] @ (U[:, :k].T @ f))) for k in (2, 3)}
    dmin = min(d.values())
    flag = 'likely' if dmin < BASELINE_LIKELY else ('possible' if dmin < BASELINE_POSSIBLE else 'none')
    btext = {'none': "no flat (baseline-like) direction in the top-3 subspace",
             'possible': "a flat (baseline-like) direction may be present",
             'likely': "a flat (baseline-like) direction is present: the time-side values then read 'not a c^2 term'; correct the baseline first"}[flag]
    baseline = dict(snr3=snr3, d2=d[2], d3=d[3], flag=flag, text=f"{btext} (SNR3 {snr3:.3g}, d2 {d[2]:.2f}, d3 {d[3]:.2f}; floor about 0.1-0.2 % of I0)")
    readable = bool(snr2 > SNR2_GATE)
    notes = []
    time_side, theta = {}, float('nan')
    if readable:
        v1, v2 = Vt[0], Vt[1]
        if v1.sum() < 0:
            v1, v2 = -v1, -v2
        c = v1 / v1.max()
        rho, theta = _closure(np.stack([v1, v2], axis=1))
        svd2 = float(np.sum(s[2:] ** 2))
        base = _resid_energy(X, np.array([c]))
        cef = float((base - _resid_energy(X, np.array([c, c ** 2]))) / max(base - svd2, 1e-12))
        apex = int(np.argmax(c))
        h = min(apex, len(c) - 1 - apex)
        parity = float('nan')
        if h >= 5:
            cn = c / np.linalg.norm(c)
            wv = v2 - (v2 @ cn) * cn
            ref = c ** 2 - (c ** 2 @ cn) * cn
            parity = _odd_fraction(wv, apex, h) - _odd_fraction(ref, apex, h)
        c_full = np.zeros(M.shape[1])
        c_full[fr] = c
        qh = (qv >= HYST_Q[0]) & (qv < HYST_Q[1])
        # The noise scale (stated error too small or too large) divides out: the observed whitened noise variance tail3 against the one the stated error implies
        # (mean of (E / e_row)^2 over the window, which is above 1 when E varies along the frames; molass-library#425)
        expected = float(np.mean((E[np.ix_(qm, fr)] / w['e_row'][qm][:, None]) ** 2))
        hyst = _hysteresis(M, E, c_full, qh) / max(tail3 / max(expected, 1e-30), 1e-30)
        time_side = {'closure_rho_min': rho, 'cef': cef, 'parity': parity, 'hysteresis': hyst}
        if not np.isfinite(parity):
            notes.append("parity is not available: the peak window is too short around the apex")
            time_side.pop('parity')
        if snr2 < 10:
            notes.append(f"SNR2 is {snr2:.3g}: the reference ranges were obtained at SNR2 of 8 and more; closer to the noise closure rises and CEF falls toward their noise values (0.24 and 0.4)")
    if flag != 'none' and readable:
        notes.append("a baseline-like direction is flagged above: it can make any second direction read 'not a c^2 term'")
    if q_max != Q_HI or q_min is not None:
        notes.append(f"the window is {'' if q_min is None else f'{q_min:g} <= '}q < {q_max:g}, not the default q < {Q_HI:g} at which the verdict thresholds were obtained; "
                     "compare with the default window when a structure at high q (a drift in the last frames) may be inside")
    verdict = second_direction_verdict(snr2, flag, time_side.get('cef'), time_side.get('closure_rho_min'))
    return SecondDirectionReport(
        verdict=verdict, snr2=snr2, readable=readable, baseline=baseline, time_side=time_side, closure_theta=theta, reference={k: v for k, v in REFERENCE.items()},
        window=dict(q_range=(float(qv[qm][0]), float(qv[qm][-1])), frames=(int(fr[0]), int(fr[-1]) + 1), n_rows=int(qm.sum())), notes=notes)
