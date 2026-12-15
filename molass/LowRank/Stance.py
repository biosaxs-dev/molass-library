"""
    LowRank.Stance
    ==============

    The analyst's stance and how a model upgrade honors it (``Copilot/DEFAULTS_PRINCIPLES.md``, P1-P4).

    A *stance* is what the analyst stated when making the quick decomposition: ``num_components``,
    ``proportions``, ``xr_peakpositions``. It is recorded on the decomposition as
    ``{name: {'value': ..., 'source': 'analyst' | 'recommended'}}`` and carried across ``upgrade()``
    (:meth:`Decomposition.copy_with_new_components`). A value that reaches ``quick_decomposition()`` explicitly is
    ``'analyst'`` (also one copied from a recommendation); ``recommend_decomposition()`` marks what the software chose
    as ``'recommended'``. Only an ``'analyst'`` ``proportions`` turns the proportions prior of the EDM upgrade on.
"""
import warnings
import numpy as np

DEFAULT_PROPORTIONS_TOLERANCE = 0.03
"""A component may be about this many share points (of the whole area) away from the stated proportions
before the prior costs as much as the misfit of the source fit."""

SHARE_LOW, SHARE_HIGH = 0.5, 2.0     # "roughly": the result is within 0.5 to 2 times the stated share
COLLAPSE_RATIO = 0.2                 # a component below this fraction of its source peak height has collapsed
COST_RATIO = 1.2                     # a residual above this multiple of the source fit's is reported as a cost
DISPLACEMENT_WIDTHS = 2.0            # a component whose peak moved more than this many widths of its source curve is reported
"""Chosen in molass-researcher experiment 82 (248 sets): the smallest of 2, 2.5, 3, 3.5 that flags the known fault (OAGI
component 2, 3.26 widths) and not its repair, with 1.2 % of the healthy upgrades flagged (limit 5 %)."""


def _moment_sigma(x, y):
    y = np.clip(np.asarray(y, dtype=float), 0, None)
    area = y.sum()
    if not area > 0:
        return float('nan')
    mu = float(np.sum(x * y) / area)
    return float(np.sqrt(np.sum(y * (x - mu) ** 2) / area))


def displaced_components(source, upgraded, widths=DISPLACEMENT_WIDTHS):
    """``[(k, source peak frame, new peak frame, displacement in widths)]`` of the components whose peak moved more than
    ``widths`` standard deviations (second moment) of their source curve."""
    found = []
    for k, (cs, cu) in enumerate(zip(source.xr_ccurves, upgraded.xr_ccurves)):
        xs, ys = [np.asarray(v, dtype=float) for v in cs.get_xy()]
        xu, yu = [np.asarray(v, dtype=float) for v in cu.get_xy()]
        s = _moment_sigma(xs, ys)
        if not (s > 0 and np.all(np.isfinite(yu))):
            continue
        ps, pu = float(xs[np.argmax(ys)]), float(xu[np.argmax(yu)])
        d = abs(pu - ps) / s
        if d > widths:
            found.append((k, ps, pu, d))
    return found


def make_stance(num_components=None, proportions=None, xr_peakpositions=None, source='analyst'):
    """The stance record for what was given to ``quick_decomposition()``."""
    stance = {}
    if num_components is not None:
        stance['num_components'] = {'value': int(num_components), 'source': source}
    if proportions is not None:
        stance['proportions'] = {'value': [float(p) for p in proportions], 'source': source}
    if xr_peakpositions is not None:
        stance['xr_peakpositions'] = {'value': [float(p) for p in xr_peakpositions], 'source': source}
    return stance


def analyst_proportions(decomposition):
    """The proportions the analyst stated (normalised), or ``None``."""
    entry = (getattr(decomposition, 'stance', None) or {}).get('proportions')
    if entry is None or entry.get('source') != 'analyst':
        return None
    p = np.asarray(entry['value'], dtype=float)
    return p / p.sum() if p.sum() > 0 else None


def relative_xr_residual(decomposition):
    """Relative residual of the summed XR component curves against the XR elution curve."""
    x, y = decomposition.xr_icurve.get_xy()
    total = sum(np.asarray(c.get_xy()[1], dtype=float) for c in decomposition.xr_ccurves)
    return float(np.linalg.norm(y - total) / np.linalg.norm(y))


def area_shares(decomposition):
    a = np.array([float(np.sum(c.get_xy()[1])) for c in decomposition.xr_ccurves])
    return a / a.sum() if a.sum() > 0 else a


def resolve_prior(decomposition, kwargs):
    """Set ``proportions_weight`` and ``proportions_target`` in ``kwargs`` for the EDM upgrade; return whether the prior is on.

    Explicit ``proportions_weight`` wins (0 switches the prior off; it then needs ``proportions_target`` or an analyst
    ``proportions``). Otherwise an analyst-stated ``proportions`` turns it on with ``proportions_tolerance`` (default
    :data:`DEFAULT_PROPORTIONS_TOLERANCE`, ``None`` switches it off): weight = (residual of the source fit / tolerance)**2."""
    weight = kwargs.get('proportions_weight', None)
    target = kwargs.get('proportions_target', None)
    stated = analyst_proportions(decomposition)
    if weight is not None:
        if float(weight) > 0 and target is None and stated is not None:
            kwargs['proportions_target'] = stated
        return float(weight) > 0
    tol = kwargs.get('proportions_tolerance', DEFAULT_PROPORTIONS_TOLERANCE)
    if tol is None or stated is None:
        return False
    if not tol > 0:
        raise ValueError("proportions_tolerance must be positive or None")
    r = relative_xr_residual(decomposition)
    kwargs['proportions_weight'] = (r / float(tol)) ** 2
    if target is None:
        kwargs['proportions_target'] = stated
    return True


def check_upgrade(source, upgraded, prior_on, stacklevel=4):
    """Report (P4) where an upgrade left the stance or its source fit: returns the messages and issues one ``UserWarning``.

    * a component outside 0.5-2 times its stated share (analyst ``proportions`` only): a stance the model cannot carry;
    * a component below 0.2 of its source peak height (always): its profile and spectrum are not reliable;
    * a component whose peak moved more than ``DISPLACEMENT_WIDTHS`` widths of its source curve (always): it may sit on another peak;
    * with the prior on, a residual above 1.2 times that of the source fit: the cost of honoring the stance."""
    msgs = []
    stated = analyst_proportions(source)
    shares = area_shares(upgraded)
    if stated is not None and len(stated) == len(shares):
        off = [(k, p, s) for k, (p, s) in enumerate(zip(stated, shares)) if s < SHARE_LOW * p or s > SHARE_HIGH * p]
        if off:
            parts = ", ".join(f"component {k + 1}: stated {p:.3f}, now {s:.3f}" for k, p, s in off)
            msgs.append(f"The {upgraded.model.upper()} model does not carry the stated proportions ({parts}). "
                        "The stance is kept as stated; options: fewer components, the EGH fit, or another model.")
    for k, (cs, cu) in enumerate(zip(source.xr_ccurves, upgraded.xr_ccurves)):
        hs, hu = float(np.max(cs.get_xy()[1])), float(np.max(cu.get_xy()[1]))
        if hs > 0 and hu < COLLAPSE_RATIO * hs:
            msgs.append(f"Component {k + 1} collapsed in the upgrade: its peak height is {hu / hs:.2f} of the source fit's, "
                        "so its scattering profile and spectrum are not reliable.")
    for k, ps, pu, d in displaced_components(source, upgraded):
        msgs.append(f"Component {k + 1} moved in the upgrade: its peak is at frame {pu:.0f} instead of {ps:.0f} ({d:.1f} widths of "
                    "the source curve), so it may sit on another peak. Compare the elution plots; another start estimate "
                    "(for EDM b <= 0 where the EGH fit shows fronting) or the source decomposition may be better (molass-library#471).")
    if prior_on:
        r0, r1 = relative_xr_residual(source), relative_xr_residual(upgraded)
        if r0 > 0 and r1 > COST_RATIO * r0:
            msgs.append(f"Honoring the stated proportions: the relative residual is {r1:.3f}, {r1 / r0:.2f} times that of the source fit ({r0:.3f}).")
    upgraded.stance_report = msgs
    if msgs:
        warnings.warn(" ".join(msgs), UserWarning, stacklevel=stacklevel)
    return msgs
