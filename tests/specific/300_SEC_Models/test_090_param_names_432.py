"""
Named access to the parameters of a component curve (molass-library#432): the meaning of ``params[3]`` depends on the model
(``tau`` for EGH, ``b`` for EDM), so ``param_dict()`` / ``tau`` / ``b`` say which is which and refuse where a model has no such parameter.
"""
import numpy as np
import pytest

from molass.LowRank.ComponentCurve import ComponentCurve
from molass.SEC.Models.EdmComponentCurve import EdmComponentCurve
from molass.SEC.Models.LkmComponentCurve import LkmComponentCurve
from molass.SEC.Models.GrmComponentCurve import GrmComponentCurve
from molass.SEC.Models.SdmComponentCurve import SdmColumn, SdmComponentCurve

X = np.arange(0, 300, dtype=float)


def test_egh_names_and_tau():
    c = ComponentCurve(X, [1.0, 100.0, 10.0, -2.5])
    assert c.param_dict() == {'H': 1.0, 'tR': 100.0, 'sigma': 10.0, 'tau': -2.5}
    assert c.tau == -2.5
    with pytest.raises(AttributeError, match="no parameter 'b'"):
        c.b


def test_edm_params3_is_b_not_tau():
    params = [10.0, 0.5, 0.4, -2017.7, 0.4, 0.2, 3.0]
    c = EdmComponentCurve(X, params)
    d = c.param_dict()
    assert list(d) == ['t0', 'u', 'a', 'b', 'e', 'Dz', 'c_inj']
    assert c.b == -2017.7 and d['c_inj'] == c.get_scale_param()
    with pytest.raises(AttributeError, match="no parameter 'tau'.*skewness"):
        c.tau


def test_lkm_and_grm_names_match_the_layout():
    lkm = LkmComponentCurve(X, Pe=50.0, t0=20.0, k_MT=0.5, R=0.3, c_inj=2.0)
    assert lkm.param_dict() == {'Pe': 50.0, 't0': 20.0, 'k_MT': 0.5, 'R': 0.3, 'c_inj': 2.0}
    grm = GrmComponentCurve(X, Pe=50.0, t0=20.0, R_p=0.1, D_eff=0.2, a_star=1.0, F_ratio=0.5, k_ext=0.3, R=0.3, c_inj=2.0)
    d = grm.param_dict()
    assert list(d) == ['Pe', 't0', 'R_p', 'D_eff', 'a_star', 'F_ratio', 'k_ext', 'R', 'c_inj']
    assert d['c_inj'] == grm.get_scale_param() == 2.0
    for c in (lkm, grm):
        with pytest.raises(AttributeError):
            c.tau


@pytest.mark.parametrize("pore_dist, rt_dist", [("mono", "exponential"), ("mono", "gamma"),
                                                 ("lognormal", "exponential"), ("lognormal", "gamma")])
def test_sdm_names_have_the_length_of_the_params_in_every_variant(pore_dist, rt_dist):
    pore = (100.0, 0.25) if pore_dist == "mono" else (4.5, 0.3)      # (poresize, timescale) or (mu, sigma)
    params = (1000.0, 1.0, 1.5, 1.5, 50.0, 10.0, 5000.0, pore[0], pore[1], 2.0)
    c = SdmComponentCurve(X, SdmColumn(params, pore_dist=pore_dist, rt_dist=rt_dist), rg=30.0, scale=1.0)
    d = c.param_dict()
    assert len(d) == len(c.params) and 't0' in d
    assert d['t0'] == pytest.approx(50.0 - 10.0)                      # x0 - tI
    with pytest.raises(AttributeError):
        c.tau


def test_uv_curve_points_to_the_xr_curve():
    from molass.SEC.Models.UvComponentCurve import UvComponentCurve
    xr = ComponentCurve(X, [1.0, 100.0, 10.0, -2.5])
    uv = UvComponentCurve(X, mapping=None, xr_ccurve=xr, scale=2.0)
    with pytest.raises(AttributeError, match="xr_ccurve.param_dict"):
        uv.param_dict()
    with pytest.raises(AttributeError):
        uv.tau


def test_a_decomposition_reads_tau_by_name():
    from molass_data import SAMPLE1
    from molass.DataObjects import SecSaxsData as SSD
    decomp = SSD(SAMPLE1).trimmed_copy().corrected_copy().quick_decomposition()
    for c in decomp.xr_ccurves:
        assert c.tau == c.get_params()[3] == c.param_dict()['tau']
