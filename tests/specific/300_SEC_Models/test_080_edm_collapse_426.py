"""
upgrade('EDM') must not collapse to zero curves when the free-EDM start estimate is absurd (molass-library#426).

The inputs are those of 20180526/OAGI (frozen in data_oagi_edm_426.json: the XR elution curve, its two EGH components, the first one
fronting, and the free-EDM start estimate) from a GUI session where the upgrade returned a zero curve and the rank-2 step then failed
as "SVD did not converge".
"""
import json
import os
import warnings

import numpy as np
import pytest

from molass.SEC.Models.Simple import egh
from molass.SEC.Models.EdmOptimizer import optimize_edm_xr_decomposition, _edm_collapsed

with open(os.path.join(os.path.dirname(__file__), "data_oagi_edm_426.json"), encoding="utf-8") as _f:
    DATA = json.load(_f)
X = np.asarray(DATA["x"], dtype=float)
Y = np.asarray(DATA["y"], dtype=float)
INIT = np.asarray(DATA["init"], dtype=float)
FLAGS = DATA["fronting_flags"]
REF = [float(np.max(egh(X, *p))) for p in DATA["egh_params"]]       # the peak heights of the EGH components the EDM curves replace


class _Curve:
    def __init__(self, x, y):
        self.x = np.asarray(x, dtype=float)
        self.y = np.asarray(y, dtype=float)

    def get_xy(self):
        return self.x, self.y


class _Decomposition:
    def __init__(self):
        self.xr_icurve = _Curve(X, Y)
        self.xr_ccurves = [_Curve(X, egh(X, *p)) for p in DATA["egh_params"]]
        self.num_components = len(self.xr_ccurves)


def _rel_residual(curves):
    ty = np.sum([c.get_y(X) for c in curves], axis=0)
    return float(np.linalg.norm(ty - Y) / np.linalg.norm(Y))


def _optimize(**kwargs):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        curves = optimize_edm_xr_decomposition(_Decomposition(), INIT.copy(), fronting_flags=FLAGS, **kwargs)
    return curves, [str(w.message) for w in caught if "collapsed" in str(w.message)]


def test_an_absurd_free_edm_start_does_not_collapse_the_fit_molass_library_426():
    assert INIT[:, 0].min() < -1000          # the start estimate of the first component is absurd (t0 = -1619 for the frames 3-365)
    curves, collapse_warnings = _optimize()
    assert not collapse_warnings and not _edm_collapsed(curves, X, Y, REF)
    assert _rel_residual(curves) < 0.35      # the collapsed fit has 0.6 (the EGH fit 0.064)
    assert all(np.max(c.get_y(X)) > 0 for c in curves)


def test_without_the_restarts_the_same_start_collapses_and_says_so_molass_library_426():
    curves, collapse_warnings = _optimize(t0_restarts=False)
    assert _edm_collapsed(curves, X, Y, REF) and collapse_warnings


class _C:
    def __init__(self, yy):
        self.yy = yy

    def get_y(self, x):
        return self.yy


def test_a_collapsed_result_is_recognised_and_a_healthy_one_is_not_molass_library_426():
    p0, p1 = DATA["egh_params"]
    assert _edm_collapsed([_C(np.zeros_like(X)), _C(egh(X, *p1))], X, Y)             # a zero curve
    assert _edm_collapsed([_C(np.full_like(X, np.nan)), _C(egh(X, *p1))], X, Y)      # a non-finite curve
    assert _edm_collapsed([_C(0.001 * egh(X, *p0)), _C(0.001 * egh(X, *p1))], X, Y)  # curves that explain nothing
    assert not _edm_collapsed([_C(egh(X, *p0)), _C(egh(X, *p1))], X, Y)
    shrunk = [_C(0.01 * egh(X, *p0)), _C(5.0 * egh(X, *p1))]                         # one component shrunk to 1 % of its EGH peak, the other absorbed the data
    assert _edm_collapsed(shrunk, X, Y, REF) and not _edm_collapsed([_C(0.9 * egh(X, *p0)), _C(1.1 * egh(X, *p1))], X, Y, REF)
