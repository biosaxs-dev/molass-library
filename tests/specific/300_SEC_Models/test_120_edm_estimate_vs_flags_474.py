"""
upgrade('edm'): the result carries the analyst's fronting flags, the estimate frees b only where the EGH fit also shows fronting
(molass-library#474, experiments 77, 86 and 87 of molass-researcher).
"""
import warnings

import pytest

import molass_data as md
from molass.DataObjects import SecSaxsData as SSD
from molass.LowRank.Stance import relative_xr_residual


@pytest.fixture(scope="module")
def egh():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return SSD(str(md.SAMPLE1)).trimmed_copy().corrected_copy().quick_decomposition()


def _upgrade(egh, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return egh.upgrade("edm", **kw)


def test_allow_keeps_the_flags_but_not_the_estimate_of_auto(egh):
    auto = _upgrade(egh)
    allow = _upgrade(egh, fronting="allow")
    n = egh.num_components
    assert auto.fronting_flags == [False] * n          # SAMPLE1 has no fronting in its EGH fit
    assert allow.fronting_flags == [True] * n          # what the analyst allowed is carried (recipe, GUI, rigorous bounds)
    assert abs(relative_xr_residual(allow) - relative_xr_residual(auto)) <= 1e-9
    assert [float(c.param_dict()["b"]) for c in allow.xr_ccurves] == [0.0] * n


def test_forbid_is_not_changed(egh):
    forbid = _upgrade(egh, fronting="forbid")
    assert forbid.fronting_flags == [False] * egh.num_components
    assert abs(relative_xr_residual(forbid) - relative_xr_residual(_upgrade(egh))) <= 1e-9
