"""
    molass-library#452 / #453, the pure-logic part: scd_to_rank for a component that was not evaluated, the flank
    function of Component.compute_range for a narrow component, and the new attribute of PairedRange.
"""
import numpy as np
import pytest
from molass import get_version
get_version(toml_only=True)     # to ensure that the current repository is used


def test_scd_to_rank_nan_is_rank_1():
    from molass.Backward.RankEstimator import scd_to_rank, RANK2_SCD_LIMIT
    assert scd_to_rank(float('nan')) == 1
    assert scd_to_rank(RANK2_SCD_LIMIT - 0.01) == 1
    assert scd_to_rank(RANK2_SCD_LIMIT) == 2


def test_inverse_flank_with_few_points_is_interpolated_not_extrapolated():
    from molass.LowRank.Component import Component
    y = np.array([0.02, 0.2, 0.9])         # three points above the low-value ratio: a cubic spline would fail (m must be > k)
    x = np.array([73.0, 75.0, 77.0])
    flank = Component._inverse_spline(y, x, 80)
    assert flank(0.2) == pytest.approx(75.0)
    assert flank(0.55) == pytest.approx(76.0)
    assert flank(1e-6) == pytest.approx(73.0)          # clamped at the end of the data, no extrapolation far outside the peak


def test_inverse_flank_with_enough_points_is_a_spline():
    from scipy.interpolate import UnivariateSpline
    from molass.LowRank.Component import Component
    y = np.array([0.02, 0.1, 0.3, 0.6, 0.9])
    x = np.arange(5, dtype=float)
    assert isinstance(Component._inverse_spline(y, x, 10), UnivariateSpline)


def test_inverse_flank_with_one_point_names_the_peak():
    from molass.LowRank.Component import Component
    with pytest.raises(ValueError, match="peak at 80"):
        Component._inverse_spline(np.array([0.5]), np.array([77.0]), 80)


def test_paired_range_component_index_default():
    from molass.LowRank.PairedRange import PairedRange
    pr = PairedRange((10, 20), peak_index=15)
    assert pr.component_index is None
