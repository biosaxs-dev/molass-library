"""
refine_edm_per_component (pass 2 of upgrade('edm')) holds an explicit b_bounds (molass-library#473; found in experiment 86).

Same frozen inputs as test_080 (20180526/OAGI, both components may front).
"""
import json
import os
import warnings

import numpy as np

from molass.SEC.Models.Simple import egh
from molass.SEC.Models.EdmOptimizer import optimize_edm_xr_decomposition, refine_edm_per_component

with open(os.path.join(os.path.dirname(__file__), "data_oagi_edm_426.json"), encoding="utf-8") as _f:
    DATA = json.load(_f)
X = np.asarray(DATA["x"], dtype=float)
Y = np.asarray(DATA["y"], dtype=float)
INIT = np.asarray(DATA["init"], dtype=float)
FLAGS = [True, True]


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


def _two_passes(b_bounds=None):
    kwargs = dict(fronting_flags=FLAGS, suppress_positive_b_warning=True)
    if b_bounds is not None:
        kwargs["b_bounds"] = b_bounds
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        curves = optimize_edm_xr_decomposition(_Decomposition(), INIT.copy(), **kwargs)
        curves = refine_edm_per_component(curves, X, Y, **kwargs)
    return [float(c.params[3]) for c in curves]


def test_pass_2_holds_a_single_b_bounds_for_all_components():
    for b in _two_passes((-3.0, 0.0)):
        assert -3.0 - 1e-9 <= b <= 1e-9


def test_pass_2_holds_per_component_b_bounds():
    bounds = [(-1.0, 0.0), (-3.0, 3.0)]
    for b, (lo, hi) in zip(_two_passes(bounds), bounds):
        assert lo - 1e-9 <= b <= hi + 1e-9
