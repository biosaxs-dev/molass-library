"""
The reports of the menu of :func:`molass.Diagnostics.diagnostics` (molass-library#491): the rank-2 family (second direction, recommended ranks, rank-2 report, the ranks hint of
the data) and the Guinier window and bounds of a decomposition; the ranks hint, the component count, the peak truncation and the error scale of the data.

Each entry is one :func:`~molass.Diagnostics.register` call: ``applies(obj)`` gives the reason when the report does not apply now, ``calls(obj)`` the call text with the
arguments filled in for this object, ``run(obj)`` the headlines for ``run=True``. The votes (``supports_rank2``) are what the disagreement check compares; they are
deliberately coarse (the individual reports say more).
"""
from molass.Diagnostics import Diagnostic, Headline, register


# --- the rank-2 family of a Decomposition ---------------------------------------------------------

def _needs_error(decomp):
    return "needs the stated error xr.E, which is missing" if decomp.xr.E is None else None


def _second_direction_calls(decomp):
    return [f"decomp.second_direction_report(frames=decomp.get_component_windows()[{k}])" for k in range(decomp.num_components)]


def _second_direction_run(decomp):
    heads = []
    for k, window in enumerate(decomp.get_component_windows()):
        try:
            report = decomp.second_direction_report(frames=window)
        except ValueError as exc:           # e.g. the window of a tiny component: keep the other components
            heads.append(Headline(f"not evaluated: {exc}", k))
            continue
        vote = True if report.verdict == 'c2' else False if report.verdict == 'not_c2' else None
        heads.append(Headline(f"{report.verdict} (SNR2 {report['snr2']:.3g})", k, vote))
    return heads


register(Diagnostic(
    'second_direction_report', 'decomposition', "is the second direction of the data around a component a c^2 term (an interparticle effect) or something else?",
    calls=_second_direction_calls, applies=_needs_error, run=_second_direction_run, cost="a few seconds per component"))


def _recommend_ranks_run(decomp):
    heads = []
    for k, rec in decomp.recommend_ranks().items():
        vote = True if rec['level'] == 'recommended' else False if rec['level'] == 'rank 1' else None
        heads.append(Headline(rec['level'], k, vote))
    return heads


register(Diagnostic(
    'recommend_ranks', 'decomposition', "which components support rank 2 (matched filter of the c^2 structure factor, Guinier-region rule)",
    calls=lambda decomp: ["decomp.recommend_ranks()"], applies=_needs_error, run=_recommend_ranks_run, cost="about 5 s per component, cached per rank vector"))


def _rank2_applies(decomp):
    return None if any(int(r) == 2 for r in (decomp.xr_ranks or [])) else "no component has rank 2 (decomp.update_xr_ranks([...]) first)"


def _rank2_report_run(decomp):
    report = decomp.rank2_report()
    return [Headline("findings: " + ", ".join(f.code for f in entry['findings']) if entry['findings'] else "no findings", k) for k, entry in report.items()]


register(Diagnostic(
    'rank2_report', 'decomposition', "what the rank-2 correction did to each rank-2 component, with the findings that call for a check",
    calls=lambda decomp: ["decomp.rank2_report()"], applies=_rank2_applies, run=_rank2_report_run, cost="seconds; the rank-2 profiles are computed once"))


# --- the Guinier window and the bounds of a Decomposition -----------------------------------------

def _rg_info_run(decomp):
    heads = []
    for info in decomp.get_rg_info():
        if info['min_q'] is None:
            heads.append(Headline(f"Rg {info['Rg']:.1f} A without a Guinier window", info['component']))
        else:
            low = ", low score" if info['low_score'] else ""
            rank1 = "" if info['rank'] != 2 else f"; rank 1: {info['rg_rank1']:.1f} A"
            heads.append(Headline(f"Rg {info['Rg']:.1f} A from q {info['min_q']:.4f}-{info['max_q']:.4f} (index {info['start']}, q*Rg {info['qrg_max']:.2f}{low}){rank1}", info['component']))
    return heads


register(Diagnostic(
    'get_rg_info', 'decomposition', "the Guinier window behind the Rg of each component",
    calls=lambda decomp: ["decomp.get_rg_info()"], run=_rg_info_run, cost="fast"))


def _component_health_run(decomp):
    from molass.LowRank.QuickImplement import component_health_findings
    findings = component_health_findings(decomp)
    if not findings:
        return [Headline("no implausible Rg or boundary apex was found")]
    # no rank-2 vote: a degenerate component says nothing about an interparticle effect
    return [Headline(text, k) for k, text in findings]


register(Diagnostic(
    'component_health', 'decomposition', "implausible component Rg or a component apex at the first or last frame",
    calls=lambda decomp: ["decomp.get_rg_info()", "decomp.get_proportions()"],
    run=_component_health_run, cost="fast"))


def _bound_report_run(decomp):
    report = decomp.bound_report()
    return [Headline(str(report).splitlines()[0] if report else "nothing is on a bound")]


register(Diagnostic(
    'bound_report', 'decomposition', "the parameters of the components that sit on a bound the library sets",
    calls=lambda decomp: ["decomp.bound_report()"], run=_bound_report_run, cost="fast"))


# --- the ranks hint of the data (also in the menu of a Decomposition: it can disagree with the reports above) ---

def _ranks_hint_run(obj):
    ssd = getattr(obj, 'ssd', obj)
    opts = ssd.recommend_decomposition_options()
    ratio = opts.info.get('low_q_ratio')
    ratio_text = "not measurable" if ratio is None else f"{ratio:.2f} against the threshold {opts.info['low_q_threshold']}"
    if 'ranks' in opts:
        return [Headline(f"ranks hint {opts['ranks']} (low-q ratio {ratio_text})", None, True)]
    return [Headline(f"no ranks hint (low-q ratio {ratio_text})", None, False if ratio is not None else None)]


register(Diagnostic(
    'ranks_hint', 'decomposition', "the ranks hint of the whole data and the low-q ratio behind it",
    calls=lambda decomp: ["decomp.ssd.recommend_decomposition_options()   # opts['ranks'], opts.info['low_q_ratio']"],
    applies=lambda decomp: None if getattr(decomp, 'ssd', None) is not None else "the decomposition has no SecSaxsData",
    run=_ranks_hint_run, cost="seconds"))

register(Diagnostic(
    'ranks_hint', 'ssd', "the ranks hint of the data (a repulsive interparticle effect is suspected below the threshold) and the low-q ratio behind it",
    calls=lambda ssd: ["ssd.recommend_decomposition_options()   # opts['ranks'], opts.info['low_q_ratio']"], run=_ranks_hint_run, cost="seconds"))


# --- the data ---------------------------------------------------------------------------------------

def _component_count_run(ssd):
    explanation = ssd.explain_component_count()
    text = f"{explanation.num_peaks} EGH peak(s), {explanation.num_components} component(s) after merging"
    if explanation.dominant and explanation.dominant.get('fronting'):
        text += "; the tallest peak is fronting, so a leading-edge remainder may be counted as another peak"
    return [Headline(text)]


register(Diagnostic(
    'explain_component_count', 'ssd', "why the recommended number of components is what it is (the EGH peaks and the merge rule)",
    calls=lambda ssd: ["ssd.explain_component_count()"], run=_component_count_run, cost="seconds"))


def _peak_truncation_run(ssd):
    messages = ssd.xr.peak_truncation().messages
    return [Headline("; ".join(messages) if messages else "no peak is cut by the start or the end of the data")]


register(Diagnostic(
    'peak_truncation', 'ssd', "is the first or the last major peak cut by the start or the end of the data?",
    calls=lambda ssd: ["ssd.xr.peak_truncation()"], run=_peak_truncation_run, cost="fast"))


def _error_scale_run(ssd):
    outside = ssd.xr.error_scale(warn=False).outside()
    if outside:
        return [Headline("the stated error looks off (true scatter / stated error): " + ", ".join(f"{label} {s:.2f}" for label, s in outside))]
    return [Headline("the stated error is within 0.67-1.5 of the true scatter in every q region")]


register(Diagnostic(
    'error_scale', 'ssd', "is the stated error xr.E right? The true scatter against the stated error per q region, without a model",
    calls=lambda ssd: ["ssd.xr.error_scale()"], applies=lambda ssd: "needs the stated error xr.E, which is missing" if ssd.xr.E is None else None,
    run=_error_scale_run, cost="seconds"))
