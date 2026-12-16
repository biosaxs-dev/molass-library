"""
    Rigorous.ObjectiveDescription
    =============================

    What the rigorous objective is made of: the seven major scores with their weights, the penalties, the flags that switch what a term computes, and the
    function that computes each. The information is read from the code that runs (the weights of ``molass_legacy.Optimizer.FvSynthesizer``, the flags of
    ``molass_legacy.Optimizer.BasicOptimizer``) when ``describe_objective()`` is called, so it cannot disagree with it (molass-library#457).

    Example
    -------
    >>> from molass.Rigorous import describe_objective
    >>> print(describe_objective())
"""
import importlib
from dataclasses import dataclass, field

MAJOR_NAMES = ("XR_2D_fitting", "XR_LRF_residual", "UV_2D_fitting", "UV_LRF_residual", "Guinier_deviation", "Kratky_smoothness", "SEC_conformance")
PENALTY_NAMES = ("mapping_penalty", "negative_penalty", "baseline_penalty", "outofbounds_penalty", "order_penalty", "control_penalty", "consistency_penalty")


@dataclass
class Term:
    """One term of the objective. ``weight`` is the weight of a major score in the synthesis (``None`` for a penalty: penalties are added)."""
    name: str
    kind: str                    # 'score' or 'penalty'
    weight: float = None
    active: bool = True
    computed_by: str = ""
    controlled_by: str = ""
    note: str = ""


@dataclass
class ObjectiveDescription:
    terms: list = field(default_factory=list)
    synthesis: str = ""
    flags: dict = field(default_factory=dict)

    def term(self, name):
        return next(t for t in self.terms if t.name == name)

    def major(self):
        return [t for t in self.terms if t.kind == "score"]

    def to_dicts(self):
        return [vars(t).copy() for t in self.terms]

    def __str__(self):
        rows = [("term", "weight", "active", "computed by", "controlled by")]
        for t in self.terms:
            weight = "" if t.weight is None else f"{t.weight:g}"
            rows.append((t.name, weight, "yes" if t.active else "NO", t.computed_by, t.controlled_by))
        widths = [max(len(r[i]) for r in rows) for i in range(5)]
        lines = ["  ".join(c.ljust(w) for c, w in zip(r, widths)).rstrip() for r in rows]
        lines.insert(1, "  ".join("-" * w for w in widths))
        notes = [f"* {t.name}: {t.note}" for t in self.terms if t.note]
        return "\n".join(["The rigorous objective (fv; lower is better; sv is derived from fv):", *lines, "", self.synthesis, *notes])

    __repr__ = __str__


def _flag(module, name, default=None):
    return getattr(module, name, default)


def describe_objective(optimizer=None):
    """Describe the rigorous objective as it is configured now.

    Parameters
    ----------
    optimizer : BasicOptimizer, optional
        A legacy optimizer (``score.optimizer``): its settings (smoothness of the Kratky term, the discreteness terms) are read from it; without it
        they are read from the legacy settings.

    Returns
    -------
    ObjectiveDescription
        ``.terms`` (name, kind, weight, active, computed_by, controlled_by, note), ``.synthesis`` (how the major scores are combined),
        ``.flags`` (the module-level switches that were read); ``print()`` shows a table.
    """
    B = importlib.import_module("molass_legacy.Optimizer.BasicOptimizer")
    S = importlib.import_module("molass_legacy.Optimizer.FvSynthesizer")
    try:
        G = importlib.import_module("molass.Guinier.GuinierDeviation")
        rgcurve_function = "normalized_rmsd" if _flag(G, "USE_NORMALIZED_RMSD_FOR_RGCURVES", True) else "frobenius_xdiffmax"
    except Exception:
        rgcurve_function = "normalized_rmsd"

    def setting(name, default=None):
        if optimizer is not None and hasattr(optimizer, name):
            return getattr(optimizer, name)
        try:
            from molass_legacy._MOLASS.SerialSettings import get_setting
            return get_setting(name)
        except Exception:
            return default

    discreteness = bool(setting("apply_rg_discreteness", False) or setting("apply_mw_integrity", False))
    weights = list(S.VALUE_WEIGHTS8 if discreteness else S.VALUE_WEIGHTS7)

    if _flag(B, "USE_NORMALIZED_RMSD", True):
        fitting, fitting_flag = "normalized_rmsd", "BasicOptimizer.USE_NORMALIZED_RMSD"
    elif _flag(B, "USE_FROBENIUS_XDIFFMAX", False):
        fitting, fitting_flag = "frobenius_xdiffmax", "BasicOptimizer.USE_FROBENIUS_XDIFFMAX"
    elif _flag(B, "USE_FEATURE_DEVIATION", False):
        fitting, fitting_flag = "feature_deviation", "BasicOptimizer.USE_FEATURE_DEVIATION"
    else:
        fitting, fitting_flag = "deformed_jsd", "BasicOptimizer.USE_JSD"
    use_rgcurve = bool(_flag(B, "USE_RGCURVE_DEVIATION", True))
    eval_peak_deviation = bool(_flag(B, "EVAL_PEAK_DEVIATION", False))
    kratky_smoothness = bool(setting("kratky_smoothness", False))
    coerce_bq = bool(_flag(B, "COERCE_BOUNDED_BQ", True))

    major = [
        Term("XR_2D_fitting", "score", weights[0], True, f"{fitting} of the XR matrix against its model", fitting_flag),
        Term("XR_LRF_residual", "score", weights[1], True, "log10 of the weighted norm of P C - D (XR) over its norm", ""),
        Term("UV_2D_fitting", "score", weights[2], True, f"{fitting} of the UV matrix against its model (frames outside the UV domain are left out)", fitting_flag),
        Term("UV_LRF_residual", "score", weights[3], True, "log10 of the norm of P C - D (UV) over its norm", ""),
        Term("Guinier_deviation", "score", weights[4], True,
             f"GuinierDeviation.compute_rgcurve_deviation ({rgcurve_function}: per-frame Rg of the data against the Rg curve of the model)" if use_rgcurve else
             "GuinierDeviation.compute_deviation (straight-line fit of each P column, distance of its Rg)",
             "BasicOptimizer.USE_RGCURVE_DEVIATION (now " + ("True" if use_rgcurve else "False") + ")",
             note=("the term is named like a fit of each P column, but by default (USE_RGCURVE_DEVIATION = True) it is the Rg-curve deviation: the "
                   "components' Rg weighted by their elution curves against the data's per-frame Guinier Rg; compute_deviation (the P-column fit) runs only "
                   "when the flag is off" + ("" if use_rgcurve else " (the flag is off now)"))),
        Term("Kratky_smoothness", "score", weights[5], True,
             "log10 of the negative part of the Kratky curves" + (" plus the spread of their differences" if kratky_smoothness else "") + ", minus 0.6",
             "setting kratky_smoothness (now " + ("on" if kratky_smoothness else "off") + ")"),
        Term("SEC_conformance", "score", weights[6], True, "MartinSynge.conformance_score of the component moments (tR, sigma), * 0.5 - 0.1", ""),
    ]
    if discreteness:
        major.append(Term("discreteness", "score", weights[7], True, "compute_rg_discreteness / compute_mw_integrity",
                          "settings apply_rg_discreteness / apply_mw_integrity"))
    penalties = [
        Term("mapping_penalty", "penalty", None, True, "compute_mapping_penalty (the objective function of the model, G-series)", ""),
        Term("negative_penalty", "penalty", None, True, "0.01 x the norm of the negative entries of P (XR and UV)", ""),
        Term("baseline_penalty", "penalty", None, True, "baseline end points (the objective function of the model)", ""),
        Term("outofbounds_penalty", "penalty", None, not coerce_bq, "sf_bounds.compute_penalty(P) when B(q) bounds are not coerced",
             "BasicOptimizer.COERCE_BOUNDED_BQ (now " + str(coerce_bq) + ")",
             note="" if not coerce_bq else "zero while COERCE_BOUNDED_BQ is True (the bound is applied to P directly)"),
        Term("order_penalty", "penalty", None, True,
             "1e3 x the squared Rg-order violations beyond a tolerance of " + str(_flag(B, "RG_ORDER_TOLERANCE", "?")) + " A"
             + (" + 1e3 x compute_peak_deviation" if eval_peak_deviation else ""),
             "BasicOptimizer.EVAL_PEAK_DEVIATION (now " + str(eval_peak_deviation) + ")",
             note="" if eval_peak_deviation else "the peak-deviation part is switched off (EVAL_PEAK_DEVIATION = False)"),
        Term("control_penalty", "penalty", None, True, "0.01 x the excess of a 2D fitting score over its LRF residual (allowance " + str(_flag(B, "SUPERIOR_2D_LRF_ALLOW", "?")) + ")", ""),
        Term("consistency_penalty", "penalty", None, True, "lrf_info.consistency_penalty (UV / XR area fractions)", ""),
    ]
    synthesis = (f"fv = {S.MEAN_WEIGHT:g} x sqrt(sum(weight x (score + 3)^2)) + {S.STDEV_WEIGHT:g} x std(score + 3) - 3 + sum(penalties) "
                 "(each score + 3 is clamped at 0 first); the weights of the major scores sum to " + f"{sum(weights):g}.")
    flags = {"USE_RGCURVE_DEVIATION": use_rgcurve, "EVAL_PEAK_DEVIATION": eval_peak_deviation, "COERCE_BOUNDED_BQ": coerce_bq,
             "fitting_function": fitting, "kratky_smoothness": kratky_smoothness, "discreteness": discreteness}
    return ObjectiveDescription(terms=major + penalties, synthesis=synthesis, flags=flags)
