"""
    Rigorous.RigorousBounds
    =======================

    Which parameters of the vector of a rigorous run sit on, or outside, a bound of the optimizer, with the name of each parameter
    (molass-library#470; #475: a start outside the bounds is clipped by the optimizer). The bounds are those of the legacy optimizer
    (``optimizer.real_bounds``, set by ``prepare_for_optimization``), for every parameter: elution, baselines, Rg, mapping, UV scales,
    mappable range and the model's own parameters; any model.

    ``rigorous_bound_report(optimizer, params)`` is the function; ``AnalysisInfo.rigorous_bound_report()`` builds the optimizer of an analysis
    folder (slow: it is the setup of a run) and checks the best result and the start of its best job.
"""
import re

import numpy as np

REL_TOL = 1e-3      # within this fraction of the width of the bounds counts as on the bound

GROUPS = ("xr_params", "xr_baseparams", "rg_params", "mapping", "uv_params", "uv_baseparams", "mappable_range")
ELEMENT_NAMES = {
    "egh": ("H", "mu", "sigma", "tau"),
    "edm": ("a", "b", "c_inj"),
}
TAIL_NAMES = {
    "egh": ("Npc", "rp", "tI", "t0", "P", "m"),       # RigorousEghParams: guess_initial_secparams
    "edm": ("t0", "u", "e", "Dz"),                    # the shared column parameters
}
FIXED_NAMES = {
    "mapping": ("mapping slope", "mapping intercept"),
    "mappable_range": ("mappable range start", "mappable range end"),
}
COLUMN_MODELS = ("sdm", "lkm", "grm")      # one height per component; the column parameters are named by the legacy optimizer


def _readable(latex):
    """``'$k_{MT,0}$'`` (legacy, components counted from 0) -> ``'k_MT of component 1'``; ``'$D_{eff}$'`` -> ``'D_eff'``."""
    s = latex.replace("$", "").replace("\\", "")
    m = re.fullmatch(r"(R|k)_\{?(?:(MT|ext),)?(\d+)\}?", s)
    if m:
        return f"{'R' if m[1] == 'R' else 'k_' + str(m[2])} of component {int(m[3]) + 1}"
    return s.replace("{", "").replace("}", "")


def _legacy_names(optimizer, n):
    try:
        names = [str(s) for s in optimizer.get_parameter_names()]
    except Exception:
        return None
    return names if len(names) == n else None


def parameter_names(optimizer, params, model=None):
    """One dict per parameter: ``index``, ``group``, ``name`` (e.g. ``'sigma of component 2'``). Generic names (``parameter #i``) when the layout is unknown."""
    n = len(params)
    try:
        pieces = optimizer.split_params_simple(np.asarray(params, dtype=float))
    except Exception:
        pieces = None
    if pieces is None or sum(np.size(p) for p in pieces) != n:
        return [dict(index=i, group="parameters", name=f"parameter #{i}") for i in range(n)]
    model = (model or "").lower()
    legacy = _legacy_names(optimizer, n) if model in COLUMN_MODELS else None
    names, i = [], 0
    for g, piece in enumerate(pieces):
        piece = np.asarray(piece)
        group = GROUPS[g] if g < len(GROUPS) else "model_params"
        size = piece.size
        for j in range(size):
            if group == "xr_params" and model in ELEMENT_NAMES and piece.ndim == 2:
                comp, el = divmod(j, piece.shape[1])
                el_names = ELEMENT_NAMES[model]
                name = f"{el_names[el] if el < len(el_names) else f'p{el}'} of component {comp + 1}"
            elif group == "xr_params" and piece.ndim == 2:
                comp, el = divmod(j, piece.shape[1])
                name = f"elution parameter {el} of component {comp + 1}"
            elif group == "xr_params" and model in COLUMN_MODELS and piece.ndim == 1:
                name = f"height of component {j + 1}"
            elif group == "rg_params":
                name = f"Rg of component {j + 1}"
            elif group == "uv_params":
                name = f"UV scale of component {j + 1}"
            elif group in FIXED_NAMES and j < len(FIXED_NAMES[group]):
                name = FIXED_NAMES[group][j]
            elif group == "xr_baseparams":
                name = f"XR baseline parameter {j}"
            elif group == "uv_baseparams":
                name = f"UV baseline parameter {j}"
            elif group == "model_params" and model in TAIL_NAMES and j < len(TAIL_NAMES[model]):
                name = TAIL_NAMES[model][j]
            elif group == "model_params" and legacy is not None:
                name = _readable(legacy[i])
            else:
                name = f"{group} {j}"
            names.append(dict(index=i, group=group, name=name))
            i += 1
    return names


class RigorousBoundReport:
    """The parameters of ``params`` that are on or outside a bound of the optimizer; ``entries`` (dicts: ``index``, ``name``, ``group``, ``value``,
    ``lower``, ``upper``, ``side``: ``'lower'``, ``'upper'``, ``'below'`` or ``'above'`` (outside the bounds)), ``n_parameters``."""

    def __init__(self, entries, n_parameters, label=""):
        self.entries = list(entries)
        self.n_parameters = n_parameters
        self.label = label
        self.start = None            # the report of the start, set by AnalysisInfo.rigorous_bound_report()

    def __bool__(self):
        return bool(self.entries)

    def __len__(self):
        return len(self.entries)

    def outside(self):
        return [e for e in self.entries if e["side"] in ("below", "above")]

    def lines(self):
        out = []
        for e in self.entries:
            if e["side"] in ("below", "above"):
                out.append(f"{e['name']} = {e['value']:.4g} is outside its bounds ({e['lower']:.4g}, {e['upper']:.4g}): the optimizer clips it to the bound")
            else:
                bound = e["lower"] if e["side"] == "lower" else e["upper"]
                out.append(f"{e['name']} = {e['value']:.4g} is on its {e['side']} bound {bound:.4g} (bounds {e['lower']:.4g} to {e['upper']:.4g})")
        return out

    def __str__(self):
        head = (self.label + ": ") if self.label else ""
        if not self.entries:
            text = head + f"none of the {self.n_parameters} parameters is on a bound of the optimizer"
        else:
            text = head + f"{len(self.entries)} of {self.n_parameters} parameters on or outside a bound of the optimizer\n  " + "\n  ".join(self.lines())
        return text if self.start is None else text + "\n" + str(self.start)

    __repr__ = __str__


def rigorous_bound_report(optimizer, params, model=None, bounds=None, rel_tol=REL_TOL, label="", min_violation=0.0):
    """Report the parameters of ``params`` that are on or outside the bounds of ``optimizer``.

    Use when: you want to know which parameters of a rigorous start or result are on, or outside, the optimizer's bounds, by name.

    Parameters
    ----------
    optimizer : legacy optimizer
        Prepared (``prepare_for_optimization``): its ``real_bounds`` are used unless ``bounds`` is given.
    params : array-like
        The parameter vector (a start, or the best parameters of a job).
    model : str, optional
        ``'egh'``, ``'edm'``, ``'sdm'``, ``'lkm'`` or ``'grm'`` name the elution and the model parameters; others get generic names for them.
    bounds : array-like of shape (n, 2), optional
    rel_tol : float, optional
        A parameter within ``rel_tol`` of the width of its bounds from a bound is reported as on it.
    min_violation : float, optional
        Drop a parameter that is outside its bounds by no more than this fraction of their width (``0.01`` is what the warning before a run uses,
        :data:`molass.Rigorous.StartBounds.MATERIAL`). Parameters on a bound are kept. Default 0: every violation is listed.
    """
    x = np.asarray(params, dtype=float)
    b = np.asarray(optimizer.real_bounds if bounds is None else bounds, dtype=float)
    if b.ndim != 2 or b.shape[0] != len(x):
        raise ValueError(f"the bounds have shape {b.shape}, the parameters {len(x)} entries")
    names = parameter_names(optimizer, x, model=model)
    entries = []
    for i, v in enumerate(x):
        lo, hi = float(b[i, 0]), float(b[i, 1])
        tol = rel_tol * (hi - lo) if np.isfinite(hi - lo) else 0.0
        if v < lo - 1e-12 * max(1.0, abs(lo)):
            side = "below"
        elif v > hi + 1e-12 * max(1.0, abs(hi)):
            side = "above"
        elif v <= lo + tol:
            side = "lower"
        elif v >= hi - tol:
            side = "upper"
        else:
            continue
        if side in ("below", "above") and np.isfinite(hi - lo) and hi > lo and max(lo - v, v - hi) <= min_violation * (hi - lo):
            continue
        entries.append(dict(index=i, name=names[i]["name"], group=names[i]["group"], value=float(v), lower=lo, upper=hi, side=side))
    return RigorousBoundReport(entries, len(x), label=label)
