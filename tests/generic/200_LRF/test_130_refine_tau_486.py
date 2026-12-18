"""A quick EGH fit must be able to give a fronting component its fronting (molass-library#486).

The sequential peel bounds tau at tau >= 0 and the joint fit is one Nelder-Mead run near that start, so a fronting second peak
ended with a tail (OAGI_INTERPARTICLE component 2: tau / sigma +0.20, least squares -0.97). ``refine_tau`` restarts the joint fit.
"""
import numpy as np
import pytest

from molass.LowRank.CurveDecomposer import refine_tau_starts
from molass.SEC.Models.Simple import egh
from scipy.optimize import minimize

X = np.arange(0.0, 365.0)
TRUTH = [[0.24, 189.0, 20.0, -9.0], [0.045, 272.0, 25.0, -24.0]]       # both fronting; the second strongly


def _make():
    rng = np.random.default_rng(0)
    y = sum(egh(X, *p) for p in TRUTH) + rng.normal(0, 1e-3, X.shape)
    shape = (2, 4)

    def objective(p):
        return float(np.sum((sum(egh(X, *q) for q in p.reshape(shape)) - y) ** 2))

    bounds = [(0, None), (0, 365), (1, 60), (-60, 60)] * 2
    return y, objective, bounds, shape


def test_refinement_frees_a_component_that_the_single_run_leaves_with_a_tail():
    y, objective, bounds, shape = _make()
    start = np.array([[0.24, 189.0, 20.0, 0.0], [0.045, 272.0, 25.0, 5.0]])       # what the peel gives: tau >= 0
    single = minimize(objective, start.flatten(), method="Nelder-Mead", bounds=bounds, options=dict(maxiter=300))
    refined = refine_tau_starts(objective, single, bounds, shape)
    assert refined.fun <= single.fun                                              # never worse: the result is a candidate
    t = refined.x.reshape(shape)
    assert t[1, 3] / t[1, 2] < -0.4                                               # the second component fronts
    assert refined.fun < 0.5 * single.fun or single.x.reshape(shape)[1, 3] < 0


def test_refinement_leaves_a_good_fit_alone():
    y, objective, bounds, shape = _make()
    good = minimize(objective, np.array(TRUTH).flatten(), method="Nelder-Mead", bounds=bounds)
    refined = refine_tau_starts(objective, good, bounds, shape)
    assert np.allclose(refined.x, good.x) or refined.fun <= good.fun


def test_the_option_is_known_to_quick_decomposition():
    from molass.LowRank.QuickOptions import KNOWN_KWARGS
    assert "refine_tau" in KNOWN_KWARGS
