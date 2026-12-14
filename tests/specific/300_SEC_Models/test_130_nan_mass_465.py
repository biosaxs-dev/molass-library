"""
A nan volume mass is reported (molass-library#465): get_volume_mass() warns with the reason instead of returning nan silently.
"""
import warnings
import numpy as np
import pytest
from molass.LowRank.Component import XrComponent


class _Guinier:
    Rg = 7.5
    Iz = 1.0


def _component(profile):
    c = XrComponent((np.arange(3.0), np.array([0.0, 1.0, 0.0])), profile, None)
    c.sg = _Guinier()
    return c


def test_nan_mass_warns_with_the_reason():
    q = np.linspace(0.01, 0.3, 30)
    bad = np.column_stack([q, -np.ones_like(q), np.ones_like(q)])          # q I(q) never positive
    with pytest.warns(UserWarning, match=r"volume mass of this component is nan \(.*positive.*\)"):
        vm = _component(bad).get_volume_mass()
    assert not np.isfinite(vm.mass)


def test_finite_mass_is_silent():
    q = np.linspace(0.01, 0.3, 30)
    good = np.column_stack([q, np.exp(-(q * 30.0) ** 2 / 3.0), np.ones_like(q)])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        vm = _component(good).get_volume_mass()
    assert np.isfinite(vm.mass)
