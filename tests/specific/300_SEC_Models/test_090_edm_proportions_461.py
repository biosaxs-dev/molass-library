"""
Soft proportions prior of the EDM upgrade (molass-library#461): off by default, needs an explicit target,
the penalty is 0 on target and grows with the share error.
"""
import numpy as np
import pytest
from molass.SEC.Models.EdmOptimizer import _proportions_penalty, resolve_proportions_target


def test_off_by_default():
    assert resolve_proportions_target({}) is None
    assert resolve_proportions_target({'proportions_weight': 0, 'proportions_target': [1, 1]}) is None


def test_target_is_required_and_normalised():
    with pytest.raises(ValueError):
        resolve_proportions_target({'proportions_weight': 1.0})
    t = resolve_proportions_target({'proportions_weight': 1.0, 'proportions_target': [8.0, 0.7, 1.3]})
    assert np.allclose(t, [0.8, 0.07, 0.13])


def test_penalty_zero_on_target_and_positive_off_target():
    y = np.ones(4)
    target = np.array([0.25, 0.75])
    assert _proportions_penalty([np.array([1, 1.0]), np.array([3, 3.0])], y, target, 1.0) == 0.0
    assert _proportions_penalty([np.array([2, 2.0]), np.array([2, 2.0])], y, target, 1.0) > 0.0
    assert _proportions_penalty([np.array([2, 2.0]), np.array([2, 2.0])], y, None, 1.0) == 0.0
