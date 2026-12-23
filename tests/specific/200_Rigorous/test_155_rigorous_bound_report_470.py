"""
rigorous_bound_report(): the parameters on or outside a bound of the optimizer, with names (molass-library#470, #475).
"""
import warnings
from types import SimpleNamespace

import numpy as np
import pytest

from molass.Rigorous.RigorousBounds import RigorousBoundReport, parameter_names, rigorous_bound_report


class FakeEdmOptimizer:
    """Two components: xr_params 2x3 (a, b, c_inj), 2 baseline, 2 Rg, 2 mapping, 2 UV scales, 3 UV baseline, 2 range, 4 column parameters."""
    sizes = ((2, 3), (2,), (2,), (2,), (2,), (3,), (2,), (4,))

    def __init__(self, bounds):
        self.real_bounds = np.asarray(bounds, dtype=float)

    def split_params_simple(self, params):
        out, i = [], 0
        for s in self.sizes:
            n = int(np.prod(s))
            out.append(np.asarray(params[i:i + n]).reshape(s))
            i += n
        return out


def _bounds(n=23):
    return [(0.0, 10.0)] * n


def test_names_follow_the_layout_of_the_vector():
    opt = FakeEdmOptimizer(_bounds())
    names = [p["name"] for p in parameter_names(opt, np.zeros(23), model="edm")]
    assert names[0] == "a of component 1" and names[1] == "b of component 1" and names[5] == "c_inj of component 2"
    assert "XR baseline parameter 0" in names and "Rg of component 2" in names and "mapping slope" in names
    assert "UV scale of component 1" in names and "mappable range end" in names
    assert names[-4:] == ["t0", "u", "e", "Dz"]


def test_column_models_are_named_and_small_violations_can_be_left_out():
    class FakeGrmOptimizer(FakeEdmOptimizer):
        sizes = ((2,), (2,), (2,), (2,), (2,), (3,), (2,), (9,))      # heights ..., then Pe t0 R_p D_eff c_inj and R, k_ext per component

        def get_parameter_names(self):
            return ["$h_0$", "$h_1$"] + ["x"] * 13 + ["$Pe$", "$t_0$", "$R_p$", "$D_{eff}$", "$c_{inj}$", "$R_0$", "$k_{ext,0}$", "$R_1$", "$k_{ext,1}$"]

    opt = FakeGrmOptimizer(_bounds(24))
    names = [p["name"] for p in parameter_names(opt, np.zeros(24), model="grm")]
    assert names[:2] == ["height of component 1", "height of component 2"]
    assert names[-9:] == ["Pe", "t_0", "R_p", "D_eff", "c_inj", "R of component 1", "k_ext of component 1", "R of component 2", "k_ext of component 2"]

    x = np.full(24, 5.0)
    x[0], x[1], x[2] = 10.05, 12.0, 0.0                    # 0.5 % above, 20 % above, on the lower bound (bounds 0 to 10)
    every = rigorous_bound_report(opt, x, model="grm")
    material = rigorous_bound_report(opt, x, model="grm", min_violation=0.01)
    assert [e["side"] for e in every.entries] == ["above", "above", "lower"]
    assert [e["name"] for e in material.entries] == ["height of component 2", names[2]]


def test_parameters_on_or_outside_the_bounds_are_named():
    opt = FakeEdmOptimizer(_bounds())
    x = np.full(23, 5.0)
    x[0] = 110.85          # a of component 1: outside (the case of molass-library#475)
    x[4] = 0.0             # b of component 2: on the lower bound
    x[22] = 10.0           # Dz: on the upper bound
    report = rigorous_bound_report(opt, x, model="edm", label="start")
    assert isinstance(report, RigorousBoundReport) and len(report) == 3
    sides = {e["name"]: e["side"] for e in report.entries}
    assert sides == {"a of component 1": "above", "b of component 2": "lower", "Dz": "upper"}
    assert [e["name"] for e in report.outside()] == ["a of component 1"]
    text = str(report)
    assert "a of component 1 = 110.8 is outside its bounds (0, 10): the optimizer clips it" in text
    assert "b of component 2 = 0 is on its lower bound 0" in text


def test_nothing_on_a_bound_is_said_so():
    report = rigorous_bound_report(FakeEdmOptimizer(_bounds()), np.full(23, 5.0), model="edm")
    assert not report and "none of the 23 parameters" in str(report)


def test_an_unknown_layout_gets_generic_names_and_a_wrong_bounds_shape_is_refused():
    opt = SimpleNamespace(real_bounds=np.array(_bounds(5)), split_params_simple=lambda p: [p[:2]])       # pieces do not add up
    report = rigorous_bound_report(opt, [0.0, 5.0, 5.0, 5.0, 5.0])
    assert [e["name"] for e in report.entries] == ["parameter #0"]
    with pytest.raises(ValueError):
        rigorous_bound_report(opt, [0.0, 1.0, 2.0])


@pytest.fixture(scope="module")
def sample1_edm_score():
    from molass_data import SAMPLE1
    from molass.DataObjects import SecSaxsData as SSD
    trimmed = SSD(SAMPLE1).trimmed_copy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        decomp = trimmed.corrected_copy().quick_decomposition().upgrade("edm")
        return decomp.score(trimmed_ssd=trimmed)


def test_a_real_edm_start_has_named_parameters_and_none_outside(sample1_edm_score):
    # SAMPLE1 has an EDM `a` above the old cap 5.0 (experiment 89): the bound follows the start now, so nothing is outside
    s = sample1_edm_score
    report = rigorous_bound_report(s.optimizer, s.params, model="edm")
    assert not [e for e in report.outside() if e["name"].startswith("a of")]          # the bound of a follows the start (#475); Dz may be outside, see experiment 93
    assert all(not e["name"].startswith("parameter #") for e in report.entries)
    pinned = [e for e in report.entries if e["name"].startswith("b of component") and e["side"] == "lower"]
    assert pinned                                                   # fronting='auto' pins b of a component the EGH fit shows no fronting
