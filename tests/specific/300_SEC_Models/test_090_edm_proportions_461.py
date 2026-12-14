"""
Soft proportions prior of the EDM upgrade (molass-library#461): the penalty is 0 when off or on target, and grows with the share error.
"""
import numpy as np
from molass.SEC.Models.EdmOptimizer import _proportions_penalty, resolve_proportions_target


class _Curve:
    def __init__(self, y):
        self._y = np.asarray(y, dtype=float)

    def get_xy(self):
        return np.arange(len(self._y)), self._y


class _Decomp:
    def __init__(self, ys):
        self.xr_ccurves = [_Curve(y) for y in ys]


def test_target_is_off_by_default():
    assert resolve_proportions_target(_Decomp([[1, 2], [3, 4]]), {}) is None
    assert resolve_proportions_target(_Decomp([[1, 2], [3, 4]]), {'proportions_weight': 0}) is None


def test_target_is_area_share_of_source():
    t = resolve_proportions_target(_Decomp([[1, 1], [3, 3]]), {'proportions_weight': 1.0})
    assert np.allclose(t, [0.25, 0.75])


def test_penalty_zero_on_target_and_positive_off_target():
    y = np.ones(4)
    target = np.array([0.25, 0.75])
    assert _proportions_penalty([np.array([1, 1.0]), np.array([3, 3.0])], y, target, 1.0) == 0.0
    assert _proportions_penalty([np.array([2, 2.0]), np.array([2, 2.0])], y, target, 1.0) > 0.0
    assert _proportions_penalty([np.array([2, 2.0]), np.array([2, 2.0])], y, None, 1.0) == 0.0
