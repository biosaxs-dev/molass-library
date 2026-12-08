"""molass-library#200: Decomposition.get_pr(), the P(r) of the components through the DENSS transform that estimate_dmax already ran."""
import warnings

import numpy as np
import pytest

from molass.SAXS.PrCurve import compute_pr
from molass.Testing import sphere_form_factor

R = 40.0
RG = R * np.sqrt(3 / 5)


def _sphere(seed=0):
    q = np.linspace(0.01, 0.3, 200)
    I = 100.0 * sphere_form_factor(q, RG)
    e = 0.01 * I + 1e-3
    return q, I + e * np.random.default_rng(seed).standard_normal(len(q)), e


@pytest.mark.fast
def test_a_given_dmax_is_used_and_bad_input_is_refused():
    curve = compute_pr(*_sphere(), dmax=80.0)
    assert curve.dmax == 80.0 and curve.rg == pytest.approx(RG, rel=0.05)
    with pytest.raises(ValueError, match="dmax must be positive"):
        compute_pr(*_sphere(), dmax=-1)
    q, I, e = _sphere()
    e = e.copy()
    e[10:] = 0.0                                                                     # no usable error beyond the first points
    with pytest.raises(ValueError, match="at least 20 points"):
        compute_pr(q, I, e)
    e = _sphere()[2].copy()
    e[::2] = np.nan                                                                  # points without a usable error are dropped
    assert compute_pr(q, I, e, dmax=80.0).rg == pytest.approx(RG, rel=0.1)


def _decomposition():
    import molass
    from molass.Testing import simulate_tiny
    molass.set_progress(False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return simulate_tiny().trimmed_copy().corrected_copy().quick_decomposition(num_components=2)


@pytest.mark.fast
def test_get_pr_of_a_component_with_a_given_dmax():
    d = _decomposition()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        curves = [d.get_pr(component=k, dmax=70.0) for k in (0, 1)]
        every = d.get_pr(dmax=70.0)
    assert [c.component for c in every] == [0, 1] and all(c.dmax == 70.0 for c in every)
    assert np.allclose(curves[1].P, every[1].P) and len(curves[0].r) == len(curves[0].P) and np.all(np.isfinite(curves[0].P))
    with pytest.raises(IndexError, match="out of range"):
        d.get_pr(component=2)
