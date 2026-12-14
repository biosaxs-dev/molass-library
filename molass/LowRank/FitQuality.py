"""
    LowRank.FitQuality.py

    The fit quality of a decomposition against the XR elution curve, and the warning of
    ``upgrade()`` when the new model fits much worse than the fit it replaces (molass-library#427).
    The collapse detection is shared with the EDM optimizer (molass-library#426).
"""
import warnings
import numpy as np

# Collapse detection (molass-library#426), shared with molass.SEC.Models.EdmOptimizer:
COLLAPSE_FLOOR = 1e-3         # a component curve below this fraction of the data peak counts as zero
COLLAPSE_RATIO = 0.05         # ... and so does one below this fraction of its EGH component's peak (collapsed: 0.00-0.03, the lowest of the healthy fits of 38 data sets: 0.08)
COLLAPSE_RESIDUAL = 0.5       # curves with a relative residual above this explain less than 75 % of the data: no fit

# The provisional 'poor' rule (molass-library#427), from the EDM upgrades of 38 local data sets
# (median residual ratio 1.11, 90th percentile 1.82; the three poor fits: 0.244 against 0.072,
# 0.478 against 0.143, 0.201 against 0.064):
POOR_RESIDUAL_RATIO = 3.0     # 'poor' when the relative residual is at least this many times the source fit's ...
POOR_RESIDUAL = 0.15          # ... and at least this


def _collapsed_arrays(cy_list, y, ref_heights=None):
    """Whether the component curves (arrays) are collapsed: one is not finite, negligible against the data peak or (with ``ref_heights``, the peak heights
    of the EGH components they replace) against its own EGH component, or together they explain too little."""
    y = np.asarray(y, dtype=float)
    ymax = float(np.max(np.abs(y)))
    total = np.zeros_like(y)
    for k, cy in enumerate(cy_list):
        cy = np.asarray(cy, dtype=float)
        if not np.all(np.isfinite(cy)):
            return True
        peak = float(np.max(np.abs(cy)))
        if peak < COLLAPSE_FLOOR * ymax or (ref_heights is not None and peak < COLLAPSE_RATIO * float(ref_heights[k])):
            return True
        total = total + cy
    return float(np.linalg.norm(total - y) / max(np.linalg.norm(y), 1e-300)) > COLLAPSE_RESIDUAL


def relative_residual(cy_list, y):
    """The norm of (data - the sum of the component curves), relative to the norm of the data.

    Parameters
    ----------
    cy_list : list of array-like
        The component curves, evaluated on the frames of ``y``.
    y : array-like
        The data curve.

    Returns
    -------
    float
        ``||sum(cy) - y|| / ||y||``; ``nan`` when a curve is not finite.
    """
    y = np.asarray(y, dtype=float)
    total = np.sum([np.asarray(cy, dtype=float) for cy in cy_list], axis=0)
    return float(np.linalg.norm(total - y) / max(float(np.linalg.norm(y)), 1e-300))


class FitQuality(dict):
    """The fit quality of a decomposition against the XR elution curve (molass-library#427).

    A plain ``dict`` with the keys below; the ``repr`` is a one-line summary.

    - ``rel_residual``: the relative residual of the component curves against the XR elution
      curve (``nan`` when a curve is not finite).
    - ``source_rel_residual``: the same for the decomposition this one was upgraded from
      (``source_decomp``, normally the EGH fit); ``None`` when this is not an upgrade result.
    - ``residual_ratio``: ``rel_residual / source_rel_residual``; ``None`` without a source.
    - ``height_ratios``: per component, its peak height against the peak height of the source
      component it replaces (collapsed fits are 0.00-0.03, healthy ones 0.08 and more);
      ``None`` without a source.
    - ``finite``: whether every component curve is finite.
    - ``stance_report``: the messages of the check of an upgrade against the analyst's stance and its source fit
      (``decomposition.stance_report``, ``molass.LowRank.Stance.check_upgrade``): a stance the model cannot carry,
      a collapsed component, the cost of the stance; an empty list when there is nothing to report.
    - ``verdict``: ``'ok'``, ``'poor'`` (the residual is at least ``POOR_RESIDUAL_RATIO`` times
      the source fit's and at least ``POOR_RESIDUAL``; a provisional rule) or ``'failed'``
      (a component curve is collapsed or not finite, molass-library#426).
    """

    def __repr__(self):
        parts = [f"relative residual {self['rel_residual']:.3g}"]
        if self['residual_ratio'] is not None:
            parts[0] += f" = {self['residual_ratio']:.2f} x the source fit's {self['source_rel_residual']:.3g}"
        elif self['source_rel_residual'] is not None:
            parts[0] += f" vs the source fit's {self['source_rel_residual']:.3g}"
        if self['height_ratios'] is not None:
            parts.append("component peak heights vs source: "
                         + ", ".join(f"{r:.2f}" for r in self['height_ratios']))
        if not self['finite']:
            parts.append("a component curve is not finite")
        for note in self.get('stance_report') or ():
            parts.append(note)
        return f"fit quality: {self['verdict']} ({'; '.join(parts)})"


def fit_quality_impl(decomposition):
    """Compute the :class:`FitQuality` of a decomposition (see ``Decomposition.fit_quality()``)."""
    x, y = decomposition.xr_icurve.get_xy()
    y = np.asarray(y, dtype=float)
    cy_list = [np.asarray(c.get_y(x), dtype=float) for c in decomposition.xr_ccurves]
    finite = bool(all(np.all(np.isfinite(cy)) for cy in cy_list))
    rel_residual = relative_residual(cy_list, y)

    source = getattr(decomposition, 'source_decomp', None)
    source_rel_residual = None
    residual_ratio = None
    height_ratios = None
    ref_heights = None
    if source is not None and getattr(source, 'xr_ccurves', None) is not None:
        scy_list = [np.asarray(c.get_y(x), dtype=float) for c in source.xr_ccurves]
        source_rel_residual = relative_residual(scy_list, y)
        if finite and source_rel_residual > 0:
            residual_ratio = rel_residual / source_rel_residual
        if len(scy_list) == len(cy_list):
            ref_heights = [float(np.max(np.abs(scy))) for scy in scy_list]
            height_ratios = [float(np.max(np.abs(cy)) / max(h, 1e-300)) if np.all(np.isfinite(cy)) else float('nan')
                             for cy, h in zip(cy_list, ref_heights)]

    if not finite or _collapsed_arrays(cy_list, y, ref_heights):
        verdict = 'failed'
    elif residual_ratio is not None and residual_ratio >= POOR_RESIDUAL_RATIO and rel_residual >= POOR_RESIDUAL:
        verdict = 'poor'
    else:
        verdict = 'ok'

    return FitQuality(rel_residual=rel_residual,
                      source_rel_residual=source_rel_residual,
                      residual_ratio=residual_ratio,
                      height_ratios=height_ratios,
                      finite=finite,
                      verdict=verdict,
                      stance_report=list(getattr(decomposition, 'stance_report', None) or []))


def warn_if_poor_fit(decomposition, stacklevel=3):
    """``upgrade()`` calls this on its result: a ``UserWarning`` when the verdict is
    ``'poor'`` or ``'failed'`` (molass-library#427).

    Returns the :class:`FitQuality`, or ``None`` when the object has no XR curves
    (e.g. a test double standing in for a Decomposition).
    """
    if getattr(decomposition, 'xr_icurve', None) is None or not getattr(decomposition, 'xr_ccurves', None):
        return None
    quality = fit_quality_impl(decomposition)
    verdict = quality['verdict']
    if verdict in ('poor', 'failed'):
        model = str(getattr(decomposition, 'model', 'new')).upper()
        if verdict == 'failed':
            head = f"The {model} fit failed: a component curve is collapsed or not finite"
        else:
            head = f"The {model} fit is poor: it fits much worse than the decomposition it was upgraded from"
        warnings.warn(
            f"{head} ({quality!r}). Try another num_components or other peak positions, "
            "or stay with the source decomposition; see fit_quality() on the result.",
            UserWarning, stacklevel=stacklevel)
    return quality
