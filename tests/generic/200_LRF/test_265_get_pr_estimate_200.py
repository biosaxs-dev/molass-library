"""molass-library#200: the Dmax estimate of Decomposition.get_pr() (about 40 s per profile: not in the fast subset)."""
import warnings

import numpy as np
import pytest

from molass.SAXS.PrCurve import compute_pr, PrCurve
from molass.Testing import sphere_form_factor

R = 40.0
RG = R * np.sqrt(3 / 5)


def test_the_pr_of_a_sphere_profile_has_the_right_rg_and_i0_and_unpacks():
    q = np.linspace(0.01, 0.3, 200)
    I = 100.0 * sphere_form_factor(q, RG)
    e = 0.01 * I + 1e-3
    curve = compute_pr(q, I + e * np.random.default_rng(0).standard_normal(len(q)), e)
    assert isinstance(curve, PrCurve) and curve.rg == pytest.approx(RG, rel=0.05) and curve.I0 == pytest.approx(100.0, rel=0.05)
    r, P, Perr, dmax = curve
    assert len(r) == len(P) == len(Perr) and dmax == curve.dmax and dmax > 2 * R * 0.9 and curve.sasrec is not None
    assert "dmax=" in repr(curve) and curve.component is None


def test_get_pr_estimates_dmax_for_each_component():
    import molass
    from molass.Testing import simulate_tiny
    molass.set_progress(False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d = simulate_tiny().trimmed_copy().corrected_copy().quick_decomposition(num_components=2)
        first = d.get_pr(component=0)
    r, P, Perr, dmax = first
    assert dmax > 0 and len(r) == len(P) == len(Perr) and first.component == 0
