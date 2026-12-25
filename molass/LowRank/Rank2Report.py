"""
    LowRank.Rank2Report.py

    ``decomposition.rank2_report()`` (molass-library#420): one call for what the rank-2 (interparticle) correction did, per rank-2 component: the method and
    its options, the bound (K, sigma, cut-off), how much of the data the bound lets through (mean weight, violation fraction), what the curve refinement
    did, the Rg of the corrected and of the uncorrected profile under more than one convention, what can be said about the propagated error (it is the statistical error only,
    given the curve and K; molass-library#440), and the warnings (which are lost when ``warn=False`` or when the result is cached).
"""
import numpy as np


class Rank2Report(dict):
    """A ``dict`` keyed by the component index (rank-2 components only); each value is a dict. The ``repr`` is a short text that can be pasted into a status record."""

    def __repr__(self):
        if not len(self):
            return "Rank2Report: no rank-2 component"
        lines = []
        for k, r in self.items():
            lines.append(f"component {k}: {r['method']}" + (f", options {r['options']}" if r['options'] else ""))
            if r.get('note'):
                lines.append(f"  {r['note']}")
                continue
            if r['method'] == 'soft_bounded':
                lines.append(f"  bound: K = {r['K']:.3g}, sigma = {r['sigma']:.1f} A, L = {r['L']:g}, cut-off pi/R = {r['cutoff_q']:.4f} 1/A")
                lines.append(f"  data against bound: mean weight (1.5 <= q Rg <= 3.5) = {r['weight_mid']:.2f} (1 = all data, 0 = no correction), "
                             f"violation fraction = {r['violation_fraction']:.2f}")
                ref = r['refinement']
                lines.append("  curve refinement: " + ("off" if ref is None else
                             f"{'ended at a bound' if ref['at_bound'] else 'inside its bounds'}, largest change of the curve (peak = 1) = {ref['max_curve_change']:.3f}, "
                             f"median ratio to the library curve (where it is above 10 % of its peak) = {ref['median_ratio']:.3f}"))
                if ref is not None:
                    lines.append("    the refined curve is an effective curve for the c^2 model, not the EGH or UV curve (Decomposition.get_component_curves(refined=True))")
            else:
                lines.append(f"  bound: K = {r['K']:.3g}, L = {r['L']:.3g}, R = {r['R']:.1f} A, cut-off pi/R = {r['cutoff_q']:.4f} 1/A"
                             f"{' (L at the penalty bound)' if r['L_penalized'] else ''}")
                lines.append(f"  clipped: band {r['clipped_fraction']['band']:.0%}, above the band {r['clipped_fraction']['above_b2']:.0%}; "
                             f"largest move into A(q) in the band {r['max_move_in_band']:.1%}")
            for name, conv in (("corrected", r['rg_corrected']), ("uncorrected (rank 1)", r['rg_uncorrected'])):
                lines.append(f"  Rg {name}: " + "; ".join(f"{n} {v['Rg']:.2f} A" + (f" (score {v['score']:.2f}{', low' if v.get('low_score') else ''})" if v.get('score') is not None else "")
                                                         for n, v in conv.items()) + f"; spread {conv.spread:.2f} A")
            unc = r.get('uncertainty')
            if unc is not None:
                lines.append(f"  uncertainty (Pe of get_xr_matrices): statistical only, given the curve and K; Pe/|P| in the Guinier region {unc['rel_guinier']:.3g}, "
                             f"cond([c, c^2]) {unc['cond_c_c2']:.3g}, share of the profile outside the span of the data {unc['outside_fraction']:.1%}")
            imp = r['impact']
            ext = r.get('extensibility')
            lines.append("  lower-q Guinier plot (ln I below q Rg 0.7 against the line from q Rg 0.7-1.2): " + (
                "could not be compared with rank 1" if ext is None else
                f"rank 1 {ext['d_rank1']:+.1%} -> corrected {ext['d_corrected']:+.1%} ({ext['status'].replace('_', ' ')})"))
            cdep = r.get('c_dependence')
            lines.append("  lowest q against the concentration along the peak: " + (
                "could not be tested" if cdep is None else
                f"{cdep['verdict']} (t_c {cdep['t_c']:+.1f}, t_time {cdep['t_time']:+.1f}, rise/fall z {cdep['rise_fall_z']:+.1f}, relative change per unit c {cdep['b']:+.3f})"))
            vs_c = r.get('rg_against_c')
            if vs_c and vs_c['bins']:
                dilute = "" if vs_c['rg_dilute'] is None else f"; extrapolated to c = 0: {vs_c['rg_dilute']:.2f} A (noisy, no error)"
                lines.append("  Rg against c inside the peak (from the lowest q): " + ", ".join(f"c {b['c']:.2f}: {b['rg']:.2f} A" for b in vs_c['bins']) + dilute)
            lines.append("  impact: Rg " + "; ".join(f"{g['convention']} {g['uncorrected']:.2f} -> {g['corrected']:.2f} A ({g['change_pct']:+.1f} %)" for g in imp['rg']))
            sh = imp['shape']
            if sh is None:
                lines.append("  impact: the shape of A(q) against rank 1 could not be compared (too few points at high q)")
            else:
                lines.append(f"  impact: A(q) shape against rank 1 (normalised at q*Rg >= {sh['high_from']:g}, Rg = {sh['rg']:.1f} A): " + ", ".join(
                    f"{name} {v['median_pct']:+.1f} % (max {v['max_abs_pct']:.1f})" for name, v in sh['regions'].items() if v is not None))
            for f in r['findings']:
                lines.append(f"  finding [{f.code}]: {f.plain}")
                lines.append(f"    affects: {f.region}; check: {f.check}")
            if r['findings']:
                lines.append("  (the thresholds behind the findings are provisional; a finding is not a risk level)")
            else:
                lines.append("  no findings")
        return "\n".join(lines)


HIGH_FROM = 3.5          # q*Rg from which the profile is taken as unchanged by the correction (it fades out there)
REGIONS = (("Guinier", 0.0, 1.3), ("mid", 1.3, HIGH_FROM), ("high", HIGH_FROM, np.inf))
BEND_MIN = 0.005         # ln units (0.5 percentage points): the same size as F2_MIN of the rank recommendation; below it the lower-q plot counts as straight
UPTURN_MIN = 0.01        # the low-q region lies this far (ln units) above the line at rank 1: an upturn
DEGENERATE_COND = 5.0    # condition number of the unit-norm elution curves from which the components cannot be separated
C_WINDOW_LEVEL = 0.15    # the frames of a component used by the c-dependence test: its curve above this fraction of the maximum (molass-researcher 70b)
# findings of the comparison that get_xr_matrices() also warns about; c_dependence_loop is left out: on real data it depends on the trimming (molass-library#476)
WARNED_CODES = ('rank2_adds_bend', 'lowq_upturn', 'components_degenerate')
UNCERTAINTY_NOT_INFORMATIVE = 1.0   # Pe / |P| (median in the Guinier region) from which the propagated error is as large as the profile itself (molass-library#440)


def lower_q_extensibility(qv, P_corrected, P_uncorrected):
    """The departure of the lower-q Guinier plot from its line, at rank 1 and with the correction (molass-library#435).

    ``D`` is the mean departure of ln I below q Rg 0.7 from the line fitted in q Rg 0.7-1.2 (:func:`molass.LowRank.RecommendRanks.guinier_depth`; negative: the plot bends
    down at the lowest q, as a repulsive interparticle effect does). Returns ``None`` when either profile has no readable Guinier region, else a dict ``d_rank1``, ``d_corrected``,
    ``rg_rank1``, ``rg_corrected`` (fractions of the intensity, Angstrom) and ``status``: ``'adds_bend'`` (the departure grows by more than 0.5 percentage points), ``'upturn'``
    (above the line by more than 1 % at rank 1), ``'improved'`` (a bend of rank 1 is reduced by more than 0.5 points), ``'straight'`` (both within 0.5 points) or ``'unchanged'``.
    The thresholds are provisional (molass-researcher experiment 70).
    """
    from molass.LowRank.RecommendRanks import guinier_depth
    g1, g2 = guinier_depth(qv, P_uncorrected), guinier_depth(qv, P_corrected)
    if g1 is None or g2 is None:
        return None
    (rg1, d1), (rg2, d2) = g1, g2
    if abs(d2) - abs(d1) > BEND_MIN:
        status = 'adds_bend'
    elif d1 > UPTURN_MIN:
        status = 'upturn'
    elif d1 < -BEND_MIN and abs(d1) - abs(d2) > BEND_MIN:
        status = 'improved'
    elif abs(d1) <= BEND_MIN and abs(d2) <= BEND_MIN:
        status = 'straight'
    else:
        status = 'unchanged'
    return dict(d_rank1=float(d1), d_corrected=float(d2), rg_rank1=float(rg1), rg_corrected=float(rg2), status=status)


def extensibility_findings(ext, cond=None):
    """The :class:`~molass.LowRank.Findings.Finding` records of the comparison with rank 1 (``ext`` of :func:`lower_q_extensibility`, ``cond`` the condition number of the elution curves)."""
    from molass.LowRank.Findings import Finding
    out = []
    if ext is None:
        out.append(Finding(
            code='extensibility_unavailable',
            text="the lower-q Guinier plot could not be compared with rank 1: fewer than 5 points below q Rg 0.7 or no reference line in q Rg 0.7-1.2",
            plain="The lowest-q part of the Guinier plot is too short (or has no reference line) to tell whether the correction straightened it or added a bend: "
                  "the correction cannot be checked from the data here.",
            region="lower q (q Rg < 0.7)",
            check="Trim less at small angles (small_angle_limit) if the data allow; compare the Rg with Ranks = 1.",
            values={}))
    elif ext['status'] == 'adds_bend':
        d1, d2 = ext['d_rank1'], ext['d_corrected']
        out.append(Finding(
            code='rank2_adds_bend',
            text=f"the correction increases the departure of the lower-q Guinier plot from its line: rank 1 {d1:+.1%}, corrected {d2:+.1%} (ln I below q Rg 0.7 against the line from q Rg 0.7-1.2)",
            plain=f"At rank 1 the lowest-q part of the Guinier plot is {'straight' if abs(d1) <= BEND_MIN else f'off its line by {d1:+.1%}'}; with the correction it is off by {d2:+.1%}: "
                  f"the correction imposes a bend that the data do not show at rank 1 (the Rg changes by {(ext['rg_corrected'] / ext['rg_rank1'] - 1) * 100:+.1f} %).",
            region="lower q (q Rg < 0.7) and the Guinier Rg",
            check="Compare with Ranks = 1; use rank 1 unless the elution of this component also points to an interparticle effect.",
            values=dict(d_rank1=d1, d_corrected=d2, threshold=BEND_MIN)))
    elif ext['status'] == 'upturn':
        out.append(Finding(
            code='lowq_upturn',
            text=f"at rank 1 the lowest q lies above the line of the Guinier plot ({ext['d_rank1']:+.1%}): an attractive effect, aggregation or a baseline error; rank 2 is not expected to help",
            plain=f"At rank 1 the lowest-q part of the Guinier plot bends up ({ext['d_rank1']:+.1%}), not down: this points to attraction, aggregation or a baseline error. "
                  f"The interparticle correction (Ranks = 2) is not expected to help.",
            region="lower q (q Rg < 0.7)",
            check="Look at the baseline and at the Rg across the peak; compare with Ranks = 1.",
            values=dict(d_rank1=ext['d_rank1'], threshold=UPTURN_MIN)))
    if cond is not None and cond >= DEGENERATE_COND:
        out.append(Finding(
            code='components_degenerate',
            text=f"the elution curves of the components are nearly collinear (condition number {cond:.1f} >= {DEGENERATE_COND:g}): they cannot be separated reliably",
            plain=f"The components elute almost together (condition number {cond:.1f}): the data cannot separate them, so a per-component correction (and any per-component reading) is not reliable.",
            region="all q",
            check="Treat the overlapping components as one, or compare with a decomposition with fewer components.",
            values=dict(condition_number=float(cond), threshold=DEGENERATE_COND)))
    return out


def _c_dependence_findings(cdep):
    """The finding ``c_dependence_loop`` (molass-library#476) from :func:`molass.LowRank.CDependence.c_dependence`, as a list of zero or one Finding."""
    from molass.LowRank.Findings import Finding
    if cdep is None or cdep['verdict'] != 'loop':
        return []
    numbers = f"t_time {cdep['t_time']:+.1f}, rise/fall z {cdep['rise_fall_z']:+.1f}, t_c {cdep['t_c']:+.1f}"
    return [Finding(
        code='c_dependence_loop',
        text=f"the low-q change along this peak does not follow the concentration alone ({numbers}): it does not look like a c^2 term",
        plain="The change at the lowest q along this peak also depends on time or differs between the rise and the fall. That does not look like an "
              "interparticle (c^2) term: another species or a drift is more likely.",
        region="the lowest q across the frames of the peak",
        check="Compare with Ranks = 1 and with a decomposition with one more component; look at the Rg across the peak and at the baseline. The verdict can depend on "
              "which lowest q are kept: compare with trimmed_copy(small_angle_limit='none').",
        values=dict(t_c=cdep['t_c'], t_time=cdep['t_time'], rise_fall_z=cdep['rise_fall_z'], b=cdep['b']))]


def _elution_condition(curves):
    """Condition number of the unit-norm elution curves (``None`` for one component)."""
    return None if len(curves) < 2 else float(np.linalg.cond(curves / np.linalg.norm(curves, axis=1, keepdims=True)))


def uncertainty_summary(qv, P, Pe, rg, c, M_denoised, n_directions):
    """What can be said about the propagated error ``Pe`` of a corrected profile ``P`` (molass-library#440).

    ``Pe`` of ``get_xr_matrices()`` is the **statistical** error only: the stated error ``E`` propagated through the estimator
    (:func:`molass.LowRank.ErrorPropagate.compute_propagated_error` for plain fits and the Bounded LRF; the soft-bounded LRF's own propagation, molass-library#448), **given** the
    elution curve and the strength ``K``. The curve and ``K`` are first-order errors that it does not contain, nor the bias of the correction (molass-researcher experiment 66: with a
    refined curve the profile is still biased by about 1 % at low q, which is of the size of ``Pe`` or larger). In simulations the scatter of the soft-bounded profile over noise draws
    was 1.0-1.35 times ``Pe`` over the whole q range.

    Returns a dict: ``statistical_only`` (always True), ``rel_guinier`` (median ``Pe / |P|`` where ``q Rg < 1.3``, ``nan`` if there is none or ``Pe`` is missing), ``cond_c_c2`` (condition
    number of the unit-norm ``[c, c^2]``: the noise of the c^2 term is amplified by it), ``outside_fraction`` (the share of the norm of ``P`` outside the span of the leading
    ``n_directions`` singular vectors of the denoised matrix: how far the correction moved the profile out of what the data span) and ``finite`` (all of ``Pe`` finite).
    """
    qv, P = np.asarray(qv, float), np.asarray(P, float)
    c = np.asarray(c, float)
    unit = np.array([c / np.linalg.norm(c), c ** 2 / np.linalg.norm(c ** 2)])
    cond = float(np.linalg.cond(unit)) if np.all(np.isfinite(unit)) else float("nan")
    U = np.linalg.svd(np.asarray(M_denoised, float), full_matrices=False)[0][:, :max(1, int(n_directions))]
    outside = float(np.linalg.norm(P - U @ (U.T @ P)) / np.linalg.norm(P))
    rel, finite = float("nan"), None
    if Pe is not None:
        Pe = np.asarray(Pe, float)
        finite = bool(np.all(np.isfinite(Pe)))
        window = (qv * rg < 1.3) & np.isfinite(Pe) & np.isfinite(P) & (P != 0) if rg and np.isfinite(rg) else np.zeros(len(qv), bool)
        if window.any():
            rel = float(np.median(Pe[window] / np.abs(P[window])))
    return dict(statistical_only=True, rel_guinier=rel, cond_c_c2=cond, outside_fraction=outside, finite=finite)


def uncertainty_findings(summary):
    """The :class:`~molass.LowRank.Findings.Finding` of an uncertainty that carries no information (``uncertainty_summary``): not finite, or as large as the profile in the Guinier region."""
    from molass.LowRank.Findings import Finding
    rel, finite = summary["rel_guinier"], summary["finite"]
    if finite is False or (np.isfinite(rel) and rel >= UNCERTAINTY_NOT_INFORMATIVE):
        return [Finding(
            code="uncertainty_not_informative",
            text=("the propagated error of the corrected profile is not finite" if finite is False else
                  f"the propagated error is as large as the corrected profile in the Guinier region (median Pe/|P| = {rel:.3g} >= {UNCERTAINTY_NOT_INFORMATIVE:g})"),
            plain="The error bars of this corrected profile are as large as the profile itself (or not defined) in the part that sets the Rg: the Rg and any significance "
                  "test that uses these errors say nothing here.",
            region="the Guinier region and the Rg",
            check="Compare with Ranks = 1; look at the conditioning of the curves (components_degenerate) and the noise level; do not read significance from these errors.",
            values=dict(rel_guinier=float(rel), finite=finite, threshold=UNCERTAINTY_NOT_INFORMATIVE, cond_c_c2=summary["cond_c_c2"]))]
    return []


def profile_shape_change(qv, A_corrected, A_uncorrected, rg):
    """How much the correction changes the **shape** of A(q) against the uncorrected (rank 1) profile, per region of ``q*Rg``.

    The units of the two A(q) differ (the refined concentration curve changes the scale), so the ratio ``A_corrected / A_uncorrected`` is divided by its median
    over the high-q region (``q*Rg >= 3.5``), where the correction fades out; the change is that ratio minus 1. Returns ``None`` when the high-q region has
    fewer than 5 usable points, else a dict ``rg``, ``high_from`` and ``regions``: region name (``'Guinier'`` ``q*Rg < 1.3``, ``'mid'`` ``1.3 <= q*Rg < 3.5``, ``'high'``) ->
    ``dict(median_pct, max_abs_pct, n)`` (``None`` for an empty region).
    """
    qv, a, b = (np.asarray(x, float) for x in (qv, A_corrected, A_uncorrected))
    ok = np.isfinite(a) & np.isfinite(b) & (a > 0) & (b > 0)
    qrg = qv * rg
    ratio = np.full(len(qv), np.nan)
    ratio[ok] = a[ok] / b[ok]
    high = ok & (qrg >= HIGH_FROM)
    if high.sum() < 5:
        return None
    change = ratio / np.median(ratio[high]) - 1.0
    regions = {}
    for name, lo, hi in REGIONS:
        m = ok & (qrg >= lo) & (qrg < hi)
        regions[name] = None if not m.any() else dict(median_pct=float(np.median(change[m]) * 100), max_abs_pct=float(np.max(np.abs(change[m])) * 100), n=int(m.sum()))
    return dict(rg=float(rg), high_from=HIGH_FROM, regions=regions)


def _second_direction_finding(decomp, window, rg_before=None, rg_after=None):
    """The finding ``second_direction_not_c2`` (molass-library#487) for a rank-2 component, as a list of zero or one :class:`~molass.LowRank.Findings.Finding`.

    The verdict of ``decomp.second_direction_report(frames=window)`` is ``'not_c2'`` or ``'unclear'``: the extra signal around this component's peak is not
    (clearly) a c^2 term, so rank 2 is more likely to absorb a second species, a composition change or the tail of a neighbour than an interparticle effect
    (known-truth simulations, molass-researcher experiment 95: +1.4 to +3.0 A in the Rg with no c^2 term present; the verdict was never ``'c2'`` there).
    No finding for ``'c2'``, ``'none'`` (the second direction is below the noise: no evidence either way) or ``'baseline'``, and none when the report cannot be made
    (a window with fewer than 20 frames, no stated error). ``rg_before`` and ``rg_after`` (the Rg at rank 1 and with the correction) are put into the texts when given.
    """
    from molass.LowRank.Findings import Finding
    try:
        report = decomp.second_direction_report(frames=window)
    except Exception:
        return []
    if report.verdict not in ('not_c2', 'unclear'):
        return []
    rg_text = ""
    if rg_before is not None and rg_after is not None and np.isfinite(rg_before) and np.isfinite(rg_after):
        rg_text = f" The Rg is {rg_after:.1f} A with the correction against {rg_before:.1f} A at rank 1 ({rg_after - rg_before:+.1f} A)."
    snr2 = float(report['snr2'])
    return [Finding(
        code='second_direction_not_c2',
        text=f"Rg inflation caveat: the second direction of this component's peak does not look like a c^2 term (half-maximum window, frames {window[0]}-{window[1] - 1}; second_direction_report: '{report.verdict}', SNR2 {snr2:.3g}): "
             f"more likely a second species or a composition change than an interparticle effect.{rg_text}",
        plain=f"Rg inflation caveat. The extra signal around this peak is not clearly an interparticle (c^2) term (verdict '{report.verdict}'): it looks more like a second species, a "
              f"composition change along the peak or the tail of a neighbour, which Ranks = 2 then absorbs into the profile and can raise the Rg.{rg_text}",
        region="the whole profile of this component (the Guinier Rg in particular)",
        check="Compare with Ranks = 1 and with a decomposition with one more component; see second_direction_report(frames=get_component_windows()[k]).",
        values=dict(verdict=report.verdict, snr2=snr2, window=tuple(int(v) for v in window),
                    rg_rank1=None if rg_before is None else float(rg_before), rg_corrected=None if rg_after is None else float(rg_after)))]


def truncation_findings(trunc, window, n_frames):
    """The findings of a peak cut by the data boundary for a component whose half-maximum ``window`` (start, stop) reaches that boundary (molass-library#436)."""
    from molass.Peaks.Truncation import EDGE_FRAMES
    from molass.LowRank.Findings import Finding
    out = []
    if trunc is None:
        return out
    if trunc['truncated_end'] and window[1] >= n_frames:
        out.append(Finding(
            code='truncated_end',
            text=trunc.messages[-1],
            plain="The elution ends inside this component's peak: the baseline cannot be anchored after it and the last frames may carry a drift, which the "
                  "correction can mistake for an interparticle effect.",
            region=f"the last frames (the peak window reaches the last of the {n_frames})",
            check="Compare with a window that stops before the drift, or measure further into the tail.",
            values=dict(end=trunc['end'], threshold=trunc['threshold'], edge_frames=EDGE_FRAMES)))
    if trunc['truncated_start'] and window[0] <= 0:
        out.append(Finding(
            code='truncated_start',
            text=trunc.messages[0],
            plain="The data start inside this component's peak: the baseline cannot be anchored before it.",
            region="the first frames",
            check="Compare with a window that starts later, or measure from before the peak.",
            values=dict(start=trunc['start'], threshold=trunc['threshold'], edge_frames=EDGE_FRAMES)))
    return out


def build_rank2_report(decomp):
    """Build the :class:`Rank2Report` of a :class:`~molass.LowRank.Decomposition.Decomposition` (see ``Decomposition.rank2_report``)."""
    from molass.Guinier.RgConventions import rg_conventions
    from molass.LowRank.CDependence import c_dependence, rg_against_c
    from molass.LowRank.LowRankInfo import compute_lowrank_matrices

    report = Rank2Report()
    ranks = decomp.xr_ranks or [1] * decomp.num_components
    rank2 = [k for k, r in enumerate(ranks) if r == 2]
    if not rank2:
        return report
    xr = decomp.xr
    curves = np.array([np.asarray(c.get_xy()[1], float) for c in decomp.xr_ccurves])
    cond = _elution_condition(curves)
    try:
        trunc, windows = xr.peak_truncation(), decomp.get_component_windows(0.5)
    except Exception:
        trunc, windows = None, None
    try:
        c_windows = decomp.get_component_windows(C_WINDOW_LEVEL)
    except Exception:
        c_windows = None
    _M, _C, P, Pe = decomp.get_xr_matrices()                              # fills (or reuses the cache of) the diagnostics
    _M1, _C1, P1, Pe1 = compute_lowrank_matrices(xr.M, decomp.xr_ccurves, xr.E, [1] * decomp.num_components)
    method = decomp.rank2_method
    infos = decomp.soft_bounded_info if method == 'soft_bounded' else decomp.bounded_lrf_info
    for k in rank2:
        entry = dict(method=method, options=dict(decomp.rank2_options) if method == 'soft_bounded' else {})
        info = (infos or {}).get(k)
        if info is None:
            entry['note'] = "not corrected: no valid Rg seed for the bound (the profile of the first pass has no Guinier region)"
            report[k] = entry
            continue
        entry.update(K=float(info['K']), L=float(info['L']), cutoff_q=float(info['cutoff_q']), warnings=info.warnings_list())
        if method == 'soft_bounded':
            entry.update(sigma=float(info['sigma']), weight_mid=float(info['weight_mid']), violation_fraction=float(info['violation_fraction']))
            ref = info.get('refine')
            if info.get('c_refined') is None or ref is None:
                entry['refinement'] = None
            else:
                c_lib = np.asarray(decomp.xr_ccurves[k].get_xy()[1], float) / info['c_scale']
                c_ref = np.asarray(info['c_refined'], float)
                core = c_lib >= 0.1                                       # the ratio is only read where the curve is not near zero
                entry['refinement'] = dict(at_bound=bool(ref.get('at_bound')), converged=ref.get('converged'),
                                           max_curve_change=float(np.max(np.abs(c_ref - c_lib))),
                                           median_ratio=float(np.median(c_ref[core] / c_lib[core])) if core.any() else float('nan'))
        else:
            entry.update(R=float(info['R']), L_penalized=bool(info['L_penalized']), clipped_fraction=info['clipped_fraction'],
                         max_move_in_band=float(info['max_move_in_band']))
        entry['rg_corrected'] = rg_conventions(xr.qv, P[:, k], Pe[:, k] if Pe is not None else None)
        entry['rg_uncorrected'] = rg_conventions(xr.qv, P1[:, k], Pe1[:, k] if Pe1 is not None else None)
        window = None if c_windows is None else c_windows[k]
        entry['extensibility'] = lower_q_extensibility(xr.qv, P[:, k], P1[:, k])
        entry['c_dependence'] = None if window is None else c_dependence(xr.qv, xr.M, xr.E, window)
        entry['rg_against_c'] = None if window is None else rg_against_c(xr.qv, xr.M, xr.E, window)
        if entry['rg_against_c'] is not None and (entry['c_dependence'] or {}).get('verdict') != 'c-function':
            entry['rg_against_c'].update(slope=None, rg_dilute=None)           # an extrapolation means nothing unless the change follows c
        entry['findings'] = info.findings() + extensibility_findings(entry['extensibility'], cond) + _c_dependence_findings(entry['c_dependence']) + (
            [] if trunc is None else truncation_findings(trunc, windows[k], xr.M.shape[1]))
        rg_changes = [dict(convention=name, uncorrected=float(entry['rg_uncorrected'][name]['Rg']), corrected=float(v['Rg']),
                           change_pct=float((v['Rg'] / entry['rg_uncorrected'][name]['Rg'] - 1) * 100))
                      for name, v in entry['rg_corrected'].items() if name in entry['rg_uncorrected']]
        rg_region = next((v['Rg'] for v in entry['rg_corrected'].values() if np.isfinite(v['Rg'])), None)
        entry['impact'] = dict(rg=rg_changes, shape=None if rg_region is None else profile_shape_change(xr.qv, P[:, k], P1[:, k], rg_region))
        if windows is not None:
            first = rg_changes[0] if rg_changes else None
            n_own = len(entry['warnings'])                   # the findings behind the UserWarning of the LRF stay first (molass-library#423)
            entry['findings'] = (entry['findings'][:n_own]
                                 + _second_direction_finding(decomp, windows[k], None if first is None else first['uncorrected'],
                                                             None if first is None else first['corrected'])
                                 + entry['findings'][n_own:])
        entry['uncertainty'] = uncertainty_summary(xr.qv, P[:, k], Pe[:, k] if Pe is not None else None, rg_region, curves[k], _M, sum(ranks))
        entry['findings'] = entry['findings'] + uncertainty_findings(entry['uncertainty'])
        report[k] = entry
    return report
