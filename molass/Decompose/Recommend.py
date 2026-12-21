"""
Recommend decomposition options based on automated peak detection.

This module is the backend for :meth:`SecSaxsData.recommend_decomposition_options`.
Keeping the logic here allows it to grow (multi-channel heuristics, per-sample
tuning, custom strategies) without cluttering the top-level data object.
"""
from dataclasses import dataclass
from typing import NamedTuple
import numpy as np

# ---------------------------------------------------------------------------
# EGH-peeling-based peak counting
# ---------------------------------------------------------------------------

_EGH_OVERLAP_THRESHOLD = 1.3  # spacing / sigma_sum below this → EGH peaks merge into one cluster
                               #
                               # Physical meaning: SAMPLE3 contains a single heavily-overlapping
                               # species whose elution peak is split by EGH peeling into 3 sub-peaks
                               # (frames ≈156, 194, 206).  Those sub-peaks are NOT separate components —
                               # they are artefacts of the sequential-subtraction algorithm fitting a
                               # single asymmetric peak.  The cluster-merge step folds them back into
                               # one component, restoring ncomp=1.
                               #
                               # Calibration (SAMPLE1–4):
                               #   SAMPLE3 max pair ratio = 1.232  → merged  → ncomp = 1  ✓
                               #   SAMPLE1 min pair ratio = 1.376  → kept    → ncomp = 3  ✓
                               #   SAMPLE2 min pair ratio = 1.423  → kept    → ncomp = 3  ✓
                               # Safe window: (1.232, 1.376).  1.3 sits near the centre.

# ---------------------------------------------------------------------------
# Interparticle detection helpers (Guinier low-q suppression test)
# ---------------------------------------------------------------------------

_LOWQ_SUPPRESSION_THRESHOLD = 0.95    # ratio < this → repulsive interparticle
# The ratio is taken at the first q point of the data, so it depends on the trimming. With the default
# trimming (small_angle_limit='extended', molass-library#342) SAMPLE3, measured under interparticle-inducing
# conditions, gives 0.81, SAMPLE1 0.988, SAMPLE5 0.994 and SAMPLE2/4/6 >= 0.997; the former threshold 0.995 had
# been set for the stricter 'guinier' cut and flagged SAMPLE1 and SAMPLE5 (molass-researcher experiment 53b).
_PEAK_FRAMES_THRESHOLD      = 0.1     # fraction of max integrated intensity
_GUINIER_Q_MAX_RATIO        = 1.3     # q·Rg upper bound for Guinier fit


def _peak_frames_matrix(M, threshold=_PEAK_FRAMES_THRESHOLD):
    """Return M restricted to frames where ∑_q I(q,j) > threshold × max.

    Excludes buffer (non-peak) frames.  After baseline correction those frames
    carry near-zero signal and only add noise to the SVD.
    """
    icurve = M.sum(axis=0)
    return M[:, icurve > threshold * icurve.max()]


def _guinier_func(q2, lnI0, Rg2):
    """Linearised Guinier model: ln I = ln I₀ − Rg² q² / 3."""
    return lnI0 - Rg2 * q2 / 3.0


def _low_q_suppression_ratio(qv, P1, guinier_q_max_ratio=_GUINIER_Q_MAX_RATIO):
    """Ratio P(q_min) / P_Guinier(q_min) for the leading SVD scattering profile.

    Fits the Guinier model iteratively in the region q·Rg < *guinier_q_max_ratio*,
    then compares the observed value at the lowest measured q to the extrapolation.

    Returns
    -------
    ratio : float
        < 1 → low-q suppression → repulsive interparticle effects present.
        > 1 → no suppression → clean sample.
        nan → fit failed (too few positive points or convergence error).
    Rg : float
        Fitted radius of gyration in the same units as ``qv`` (Å⁻¹ → Å).
    fit_ok : bool
    """
    from scipy.optimize import curve_fit

    # SVD eigenvectors have arbitrary sign; scattering profiles must be positive.
    if P1.mean() < 0:
        P1 = -P1

    pos = P1 > 0
    if pos.sum() < 10:
        return float('nan'), float('nan'), False

    qv_p, P1_p = qv[pos], P1[pos]
    lnP = np.log(P1_p)
    q2  = qv_p ** 2

    # Rough Rg estimate from linear Guinier fit over first 10 points.
    slope, _ = np.polyfit(q2[:10], lnP[:10], 1)
    Rg_init = np.sqrt(max(-3.0 * slope, 0.01))

    # Iterate: update Guinier window using current Rg estimate.
    popt = None
    for _ in range(5):
        mask = qv_p * Rg_init < guinier_q_max_ratio
        if mask.sum() < 4:
            return float('nan'), float('nan'), False
        try:
            popt, _ = curve_fit(_guinier_func, q2[mask], lnP[mask],
                                p0=[lnP[0], Rg_init ** 2], maxfev=2000)
        except RuntimeError:
            return float('nan'), float('nan'), False
        Rg_new = np.sqrt(max(popt[1], 0.0))
        if abs(Rg_new - Rg_init) < 0.01:
            break
        Rg_init = Rg_new

    if popt is None:
        return float('nan'), float('nan'), False

    lnI0, Rg2 = popt
    Rg = np.sqrt(max(Rg2, 0.0))
    q_min = qv_p[0]
    P_guinier = np.exp(_guinier_func(q_min ** 2, lnI0, Rg2))
    ratio = float(P1_p[0] / P_guinier)
    return ratio, Rg, True


def _interparticle_suppression_ratio(xr_data, peak_frames_threshold=_PEAK_FRAMES_THRESHOLD):
    """The low-q suppression ratio of the leading profile of the peak frames (see ``_low_q_suppression_ratio``),
    or None when it cannot be measured (too few peak frames, failed fit)."""
    M      = xr_data.M
    qv     = xr_data.q_values
    M_peak = _peak_frames_matrix(M, peak_frames_threshold)
    if M_peak.shape[1] < 4:
        return None

    U, s, _ = np.linalg.svd(M_peak, full_matrices=False)
    P1 = U[:, 0] * s[0]

    ratio, _, ok = _low_q_suppression_ratio(qv, P1)
    if not ok or np.isnan(ratio):
        return None
    return ratio


def low_q_suppression_ratio(xr_data, peak_frames_threshold=_PEAK_FRAMES_THRESHOLD):
    """The evidence behind the ``ranks`` hint of ``recommend_decomposition_options()`` (molass-library#488).

    The lowest-q intensity of the leading profile of the peak frames divided by the extrapolation of its Guinier fit: 1 is no suppression, and the hint
    ``ranks=[2, ...]`` is given below ``LOWQ_SUPPRESSION_THRESHOLD`` (0.95). The value depends on the trimming (the lowest q kept).

    Parameters
    ----------
    xr_data : XrData
        The X-ray channel, for example ``ssd.xr``.

    Returns
    -------
    float or None
        The ratio, or ``None`` when it cannot be measured (too few peak frames, failed fit).

    See also
    --------
    recommend_decomposition_options : gives the same number as ``opts.info['low_q_ratio']`` with the threshold.
    """
    return _interparticle_suppression_ratio(xr_data, peak_frames_threshold)


LOWQ_SUPPRESSION_THRESHOLD = _LOWQ_SUPPRESSION_THRESHOLD


def _has_interparticle_effects(xr_data,
                               suppression_threshold=_LOWQ_SUPPRESSION_THRESHOLD,
                               peak_frames_threshold=_PEAK_FRAMES_THRESHOLD):
    """Return True if low-q Guinier suppression indicates repulsive interparticle effects.

    Uses peak frames only (buffer frames excluded from SVD).
    Falls back to False on any fit failure (conservative: do not flag as interparticle
    unless the evidence is clear).
    """
    ratio = _interparticle_suppression_ratio(xr_data, peak_frames_threshold)
    return ratio is not None and ratio < suppression_threshold


# ---------------------------------------------------------------------------
# EGH-peeling-based component counting (replaces detect_peaks)
# ---------------------------------------------------------------------------

def _cluster_peaks(peak_list, egh_overlap_threshold):
    """Sort the EGH peaks by position and group the neighbours whose spacing / sigma_sum is below the threshold.

    Returns ``(peak_list, ratios, clusters)``: the sorted peaks ``(H, mu, sigma, tau)``, the ratio of every neighbouring pair and the clusters
    (lists of indices into the sorted peaks).
    """
    peak_list = sorted(peak_list, key=lambda p: p[1])  # sort by mu
    mus = np.array([p[1] for p in peak_list])
    sigmas = np.array([p[2] for p in peak_list])
    ratios = np.diff(mus) / (sigmas[:-1] + sigmas[1:])  # spacing / sigma_sum
    clusters = [[0]]
    for i, r in enumerate(ratios):
        if r < egh_overlap_threshold:
            clusters[-1].append(i + 1)
        else:
            clusters.append([i + 1])
    return peak_list, ratios, clusters


def _count_components_by_egh_peeling(xr_data,
                                      egh_overlap_threshold=_EGH_OVERLAP_THRESHOLD,
                                      with_num_peaks=False):
    """Count elution components via EGH peeling + cluster-merge.

    Returns
    -------
    num_components : int
    peak_positions : np.ndarray of int  (absolute frame numbers, one per cluster)
    is_overlapping : bool  (True if any cluster contains >1 EGH peak)
    num_peaks : int  (only with ``with_num_peaks``: the number of EGH peaks before merging)
    """
    from molass.Peaks.EghPeeler import egh_peel

    x = xr_data.frame_indices.astype(float)
    y = xr_data.M.sum(axis=0)
    peak_list = egh_peel(x, y)

    def result(n, positions, overlapping):
        return (n, positions, overlapping, len(peak_list)) if with_num_peaks else (n, positions, overlapping)

    if not peak_list:
        return result(2, None, True)          # fallback: 2-comp proportional

    if len(peak_list) == 1:
        return result(1, np.array([int(round(peak_list[0][1]))]), False)

    # Group consecutive peaks whose spacing/sigma_sum < threshold into one cluster.
    peak_list, ratios, clusters = _cluster_peaks(peak_list, egh_overlap_threshold)
    mus     = np.array([p[1] for p in peak_list])
    heights = np.array([p[0] for p in peak_list])

    # Each cluster → one component at the position of its tallest peak.
    peak_positions = np.array([
        int(round(mus[max(c, key=lambda i: heights[i])]))
        for c in clusters
    ])
    is_overlapping = any(len(c) > 1 for c in clusters)
    return result(len(clusters), peak_positions, is_overlapping)


FRONTING_TAU_OVER_SIGMA = -0.05      # as molass.Rigorous.FrontingPolicy.FRONTING_THRESHOLD: tau / sigma below this is a fronting peak


def _free_egh_fit(x, y, peak):
    """One EGH fitted around ``peak`` (H, mu, sigma, tau of the peeling) with tau of either sign; returns ``(H, mu, sigma, tau)`` or ``None``."""
    from scipy.optimize import minimize
    from molass.SEC.Models.Simple import egh
    H, mu, sigma, tau = [float(v) for v in peak]
    w = np.abs(x - mu) <= 3.0 * (sigma + abs(tau)) + 1.0
    if w.sum() < 8:
        return None
    xw, yw = x[w], y[w]
    scale = float(np.sum(yw ** 2)) or 1.0
    bounds = [(0.0, 2.0 * H), (mu - 3.0 * sigma, mu + 3.0 * sigma), (sigma / 4.0, 4.0 * sigma), (-4.0 * sigma, 4.0 * sigma)]
    best = None
    for tau0 in (tau, -0.5 * sigma):
        try:
            res = minimize(lambda p: float(np.sum((egh(xw, *p) - yw) ** 2)) / scale, [H, mu, sigma, tau0], bounds=bounds, method='L-BFGS-B')
        except Exception:
            continue
        if best is None or res.fun < best.fun:
            best = res
    return None if best is None else tuple(float(v) for v in best.x)


@dataclass
class ComponentCountExplanation:
    """Why the EGH peeling gives this number of components (molass-library#456): the peeled peaks, the ratio of every neighbouring pair against the
    merge threshold, the clusters, and the tau / sigma of the dominant peak when it is fitted with a free tau.

    ``peaks``: one dict per peeled peak, by position: ``H, mu, sigma, tau`` (the peeling bounds ``tau >= 0``). ``pairs``: one dict per neighbouring
    pair: ``left, right`` (indices into ``peaks``), ``spacing``, ``sigma_sum``, ``ratio`` (spacing / sigma_sum), ``merged`` (ratio below the
    threshold). ``clusters``: the components, as lists of peak indices. ``dominant``: the tallest peak with its free fit (``free_tau_over_sigma``,
    ``fronting``), or ``None``.
    """
    num_components: int
    num_peaks: int
    threshold: float
    peaks: list
    pairs: list
    clusters: list
    positions: list
    dominant: dict = None

    def __str__(self):
        lines = [f"{self.num_peaks} EGH peak(s) found by the peeling (tau >= 0), {self.num_components} component(s) after merging pairs whose "
                 f"spacing / sigma_sum is below {self.threshold:g}:"]
        for k, p in enumerate(self.peaks):
            lines.append(f"  peak {k}: H = {p['H']:.4g}, mu = {p['mu']:.1f}, sigma = {p['sigma']:.1f}, tau = {p['tau']:.1f}")
        for q in self.pairs:
            lines.append(f"  pair {q['left']}-{q['right']}: spacing {q['spacing']:.1f} / sigma sum {q['sigma_sum']:.1f} = {q['ratio']:.3f} -> "
                         + ("merged" if q['merged'] else "kept apart") + (f" (threshold {self.threshold:g})"))
        lines.append("  components: " + ", ".join("[" + " + ".join(str(i) for i in c) + "]" for c in self.clusters))
        d = self.dominant
        if d is not None and d.get('free_tau_over_sigma') is not None:
            lines.append(f"  the tallest peak (peak {d['index']}) fitted with a free tau: tau / sigma = {d['free_tau_over_sigma']:.2f}"
                         + (" -> a fronting peak: the peeling cannot give it a negative tau, so a leading-edge remainder may be counted as another peak"
                            if d['fronting'] else ""))
        return "\n".join(lines)

    __repr__ = __str__


def explain_component_count(xr_data, egh_overlap_threshold=_EGH_OVERLAP_THRESHOLD):
    """Explain the component count of ``recommend_decomposition_options()`` (molass-library#456).

    Runs the same EGH peeling and cluster-merge as the recommendation and returns a :class:`ComponentCountExplanation`; ``print()`` shows it.
    """
    from molass.Peaks.EghPeeler import egh_peel
    x = xr_data.frame_indices.astype(float)
    y = xr_data.M.sum(axis=0)
    peak_list = egh_peel(x, y)
    if not peak_list:
        return ComponentCountExplanation(0, 0, egh_overlap_threshold, [], [], [], [])
    peak_list, ratios, clusters = _cluster_peaks(peak_list, egh_overlap_threshold)
    peaks = [dict(H=float(p[0]), mu=float(p[1]), sigma=float(p[2]), tau=float(p[3])) for p in peak_list]
    pairs = [dict(left=i, right=i + 1, spacing=peaks[i + 1]['mu'] - peaks[i]['mu'], sigma_sum=peaks[i]['sigma'] + peaks[i + 1]['sigma'],
                  ratio=float(r), merged=bool(r < egh_overlap_threshold)) for i, r in enumerate(ratios)]
    heights = [p['H'] for p in peaks]
    positions = [int(round(peaks[max(c, key=lambda i: heights[i])]['mu'])) for c in clusters]
    k = int(np.argmax(heights))
    dominant = dict(index=k, free_tau_over_sigma=None, fronting=False)
    free = _free_egh_fit(x, y, peak_list[k])
    if free is not None and free[2] > 0:
        dominant.update(free_fit=dict(H=free[0], mu=free[1], sigma=free[2], tau=free[3]), free_tau_over_sigma=free[3] / free[2],
                        fronting=bool(free[3] / free[2] < FRONTING_TAU_OVER_SIGMA))
    return ComponentCountExplanation(len(clusters), len(peak_list), egh_overlap_threshold, peaks, pairs, clusters, positions, dominant)


class RecommendedOptions(dict):
    """The options of ``recommend_decomposition_options()``: a dict for ``quick_decomposition(**opts)`` that also says why.

    ``reasons`` is a list of plain sentences, one per decision (the component count and where it comes from, the
    ranks). ``explain()`` joins them. The sentences describe what the library recommended: they are not updated
    when the options are edited afterwards. ``info`` is a dict of the evidence behind the ranks hint:
    ``low_q_ratio`` (the lowest-q intensity over its Guinier extrapolation; ``None`` when it could not be measured, and absent when
    ``detect_interparticle=False``) and ``low_q_threshold`` (the hint is given below it), molass-library#488. The dict keys are the same as before; ``reasons`` and ``info`` are attributes,
    not keys, so ``quick_decomposition(**opts)`` is unaffected.
    """
    def __init__(self, *args, reasons=(), info=None, **kwargs):
        super().__init__(*args, **kwargs)
        self.reasons = list(reasons)
        self.info = dict(info or {})

    def explain(self):
        return "\n".join(self.reasons)

    def copy(self):
        return RecommendedOptions(self, reasons=self.reasons, info=self.info)


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def recommend_decomposition_options(xr_data,
                                    detect_interparticle=True,
                                    lowq_suppression_threshold=_LOWQ_SUPPRESSION_THRESHOLD,
                                    egh_overlap_threshold=_EGH_OVERLAP_THRESHOLD):
    """Recommend keyword arguments for ``quick_decomposition()`` by detecting peaks.

    Uses EGH peeling to identify elution components robustly.  Consecutive
    EGH peaks whose spacing/sigma_sum ratio falls below *egh_overlap_threshold*
    are merged into a single component (the one at the tallest peak position
    in that cluster).

    Parameters
    ----------
    xr_data : XrData
        The X-ray scattering data channel of a corrected ``SecSaxsData``.
    detect_interparticle : bool, optional
        If True (default), test for repulsive interparticle effects via the
        Guinier low-q suppression criterion.  When detected, ``ranks=[2]``
        is added to the returned options so that ``optimize_rigorously()``
        uses a rank-2 component model.
    lowq_suppression_threshold : float, optional
        The Guinier suppression ratio below which interparticle effects are
        flagged.  Default 0.95 (requires ≥5 % suppression at q_min; the
        ratio depends on the trimming, see ``_LOWQ_SUPPRESSION_THRESHOLD``).
    egh_overlap_threshold : float, optional
        EGH peak pairs with spacing/sigma_sum below this value are merged
        into one component.  Default 1.3.
        Validated on SAMPLE1–4: safe window is (1.232, 1.376).

    Returns
    -------
    RecommendedOptions
        A dict of keyword arguments ready to pass to ``quick_decomposition()``, with the
        sentences that say why in its ``reasons`` attribute (``explain()`` joins them):

        - ``{'num_components': n, 'xr_peakpositions': peaks}``
          when all clusters are single EGH peaks (well-separated).
        - ``{'num_components': n, 'proportions': [1]*n}``
          when any cluster was formed by merging overlapping EGH peaks. For ``n = 1`` this is
          just a fit of the whole curve (the overlapping peaks are one component) and
          ``proportions`` is trivial; for ``n > 1`` it is an equal-area split whose component
          parameters are less certain than with ``xr_peakpositions``.
        - ``{'num_components': 2, 'proportions': [1, 1]}``
          as a fallback when EGH peeling finds no peaks.

        Additionally, ``'ranks': [2, ...]`` is included when repulsive
        interparticle effects are detected via the Guinier low-q test. The
        evidence is in the ``info`` attribute: ``info['low_q_ratio']`` (the
        lowest-q intensity over its Guinier extrapolation) and
        ``info['low_q_threshold']`` (molass-library#488).

    See also
    --------
    low_q_suppression_ratio : the ratio alone.
    """
    n, peak_positions, is_overlapping, num_peaks = _count_components_by_egh_peeling(
        xr_data, egh_overlap_threshold=egh_overlap_threshold, with_num_peaks=True)

    if peak_positions is None:
        return RecommendedOptions({'num_components': 2, 'proportions': [1, 1]}, reasons=[
            "no peak found by the EGH peeling: 2 components with equal areas (proportions) are a fallback guess"])

    if is_overlapping:
        opts = RecommendedOptions({'num_components': n, 'proportions': [1] * n})
        if n == 1:
            opts.reasons.append(
                f"{num_peaks} overlapping EGH peaks (spacing/sigma_sum < {egh_overlap_threshold}) are taken as one component: "
                "the whole curve is fitted as one (proportions=[1] is trivial)")
        else:
            opts.reasons.append(
                f"{num_peaks} EGH peaks found, merged into {n} components where their spacing/sigma_sum is < {egh_overlap_threshold}: "
                "an equal-area split (proportions) is used instead of peak positions; the component parameters are less certain")
    else:
        opts = RecommendedOptions({'num_components': n, 'xr_peakpositions': [int(p) for p in peak_positions]})   # a list, like quick_decomposition takes it
        opts.reasons.append(
            f"{n} well-separated peak(s) found at frames {opts['xr_peakpositions']}: one component per peak")

    if detect_interparticle:
        ratio = _interparticle_suppression_ratio(xr_data)
        opts.info.update(low_q_ratio=ratio, low_q_threshold=lowq_suppression_threshold)
        if ratio is not None and ratio < lowq_suppression_threshold:
            opts['ranks'] = [2] * n
            opts.reasons.append(
                f"ranks={opts['ranks']}: the lowest-q intensity is {ratio:.2f} of the Guinier extrapolation "
                f"(< {lowq_suppression_threshold}), which suggests a repulsive interparticle effect")

    try:
        opts.reasons.extend(xr_data.peak_truncation().messages)       # a peak cut by the data boundary (molass-library#436)
    except Exception:
        pass

    return opts


# ---------------------------------------------------------------------------
# Peaks confirmed by the XR/UV mapping (molass-library#382)
# ---------------------------------------------------------------------------

CONFIRM_TOLERANCE_FRAMES = 10   # a detected peak is confirmed when a mapping peak lies this close (PROTEINS5 needs 7)
MIN_MAPPING_PEAKS = 3           # the confirmed peaks replace the detected ones only if the mapping rests on this many:
                                # with fewer (SAMPLE1: 2, SAMPLE5: 2) an unconfirmed peak is often a real component
                                # overlapping a confirmed one (SAMPLE1 at frame 110), with more (PROTEINS5: 5) it is spurious


class PeakConfirmation(NamedTuple):
    """The detected XR peaks and which of them the XR/UV mapping also sees.

    Attributes
    ----------
    positions : np.ndarray of int
        Detected peak positions (frame numbers), as ``recommend_decomposition_options()`` gives them
        (one per cluster of overlapping EGH peaks).
    confirmed : np.ndarray of bool
        ``confirmed[i]`` is True when a peak of the XR/UV mapping lies within ``tolerance`` frames of ``positions[i]``.
    num_mapping_peaks : int
        The number of peaks the mapping rests on (0 without UV data or with an implausible mapping).
    tolerance : int
        The tolerance in frames.
    """
    positions: np.ndarray
    confirmed: np.ndarray
    num_mapping_peaks: int
    tolerance: int

    @property
    def confirmed_positions(self):
        return self.positions[self.confirmed]


def confirm_peaks(positions, mapping_peak_frames, tolerance=CONFIRM_TOLERANCE_FRAMES):
    """Flag the detected ``positions`` (frames) that a peak in ``mapping_peak_frames`` lies close to."""
    positions = np.asarray([] if positions is None else positions, dtype=int)
    frames = np.asarray(mapping_peak_frames, dtype=float)
    if len(frames) == 0:
        confirmed = np.zeros(len(positions), dtype=bool)
    else:
        confirmed = np.array([bool(np.any(np.abs(frames - p) <= tolerance)) for p in positions], dtype=bool)
    return PeakConfirmation(positions, confirmed, len(frames), int(tolerance))


def restrict_to_confirmed(opts, confirmation, min_mapping_peaks=MIN_MAPPING_PEAKS):
    """``opts`` of ``recommend_decomposition_options()`` with the unconfirmed peaks left out, when the mapping
    rests on at least ``min_mapping_peaks`` peaks and at least two peaks are confirmed; otherwise ``opts`` as it is."""
    n_confirmed = int(confirmation.confirmed.sum())
    if ('xr_peakpositions' not in opts or confirmation.num_mapping_peaks < min_mapping_peaks
            or n_confirmed < 2 or n_confirmed == len(confirmation.positions)):
        return opts
    opts = RecommendedOptions(opts, reasons=getattr(opts, 'reasons', ()), info=getattr(opts, 'info', None))
    omitted = [int(p) for p, c in zip(confirmation.positions, confirmation.confirmed) if not c]
    opts['num_components'] = n_confirmed
    opts['xr_peakpositions'] = [int(p) for p in confirmation.confirmed_positions]
    opts.reasons.append(
        f"{len(omitted)} detected peak(s) at frames {omitted} are left out: the XR/UV mapping (resting on "
        f"{confirmation.num_mapping_peaks} peaks) does not see them within {confirmation.tolerance} frames")
    if 'ranks' in opts:
        opts['ranks'] = [2] * n_confirmed
    return opts
