"""
    Rigorous.StartBounds
    ====================

    A start vector of the rigorous optimizer must lie inside its bounds. When it does not, scipy clips it into the bounds
    (``OptimizeWarning: Initial guess is not within the specified bounds``) and every step of the run begins from a different,
    usually much worse model; the run then "does not improve on its start" (molass-library#475: the EDM ``a`` of OAGI_INTERPARTICLE was
    110 and 163 against an upper bound of 5.0). This module names such parameters before the run is launched.
"""
import warnings

import numpy as np

EDM_PER_COMPONENT = ('a', 'b', 'c_inj')


def start_outside_bounds(params, bounds):
    """The ``(index, value, lower, upper)`` of every parameter of ``params`` that is outside ``bounds`` (an array of ``(lower, upper)``)."""
    x = np.asarray(params, dtype=float)
    b = np.asarray(bounds, dtype=float)
    if b.ndim != 2 or b.shape[0] != len(x):
        return []
    return [(i, float(x[i]), float(b[i, 0]), float(b[i, 1])) for i in range(len(x)) if x[i] < b[i, 0] or x[i] > b[i, 1]]


def _name(i, model, num_components):
    if str(model).upper() == 'EDM' and i < num_components * len(EDM_PER_COMPONENT):
        k, j = divmod(i, len(EDM_PER_COMPONENT))
        return f"{EDM_PER_COMPONENT[j]} of component {k + 1}"
    return f"parameter #{i}"


def warn_start_outside_bounds(params, bounds, model=None, num_components=None, stacklevel=2):
    """Warn when the start is outside the bounds; returns the list of the offending parameters (empty: nothing was said)."""
    found = start_outside_bounds(params, bounds)
    if found:
        shown = ", ".join(f"{_name(i, model, num_components or 0)} = {v:.4g} (bounds {lo:.4g} to {hi:.4g})" for i, v, lo, hi in found[:6])
        more = f" and {len(found) - 6} more" if len(found) > 6 else ""
        warnings.warn(
            f"The start of the rigorous optimization is outside the bounds of the optimizer: {shown}{more}. The optimizer clips such a start into "
            "the bounds, which changes the model it starts from (usually for the worse), and the run may not improve on the start; widen the bounds "
            "of these parameters or start from other values (molass-library#475).", UserWarning, stacklevel=stacklevel)
    return found
