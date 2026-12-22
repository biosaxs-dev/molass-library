"""
A rigorous start outside the bounds of the optimizer is reported before the run (molass-library#475), and the EDM bound of `a` follows the start.
"""
import warnings

import numpy as np
import pytest

from molass.Rigorous.StartBounds import start_outside_bounds, warn_start_outside_bounds


def test_a_start_inside_the_bounds_is_silent():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert warn_start_outside_bounds([1.0, 0.0], [(0.0, 5.0), (-1.0, 1.0)]) == []


def test_the_parameters_outside_the_bounds_are_named():
    params = [110.85, -0.23, 0.30, 163.47, 0.0, 0.05]
    bounds = [(0.0001, 5.0), (-50.0, 50.0), (0.01, 1.0)] * 2
    with pytest.warns(UserWarning) as rec:
        found = warn_start_outside_bounds(params, bounds, model="EDM", num_components=2)
    assert [i for i, *_ in found] == [0, 3]
    text = str(rec[0].message)
    assert "a of component 1 = 110.8" in text and "a of component 2 = 163.5" in text and "#475" in text


def test_a_bounds_of_other_length_are_ignored():
    assert start_outside_bounds([1.0, 2.0], [(0.0, 5.0)]) == []


def test_the_edm_bound_of_a_follows_the_start():
    EdmParams = pytest.importorskip("molass_legacy.ModelParams.EdmParams").EdmParams
    p = EdmParams(3)
    x = np.zeros(p.num_params + 4)
    x[0], x[3] = 110.85, 163.47                       # a of the two components (OAGI_INTERPARTICLE, ranks [2, 1])
    x[2], x[5] = 0.30, 0.05                           # c_inj
    bounds = np.array(p.get_xr_per_comp_bounds(x[:6].reshape(2, 3)))
    assert bounds[0, 1] >= 163.47 and bounds[3, 1] >= 163.47
    small = EdmParams(3)
    assert small.get_xr_per_comp_bounds(np.array([[1.63, 0.0, 0.3], [0.5, 0.0, 0.1]]))[0][1] == 5.0   # the usual start keeps the cap


def test_the_edm_bound_of_c_inj_follows_a_start_outside_the_usual_bounds():
    """molass-library#477: a c_inj of 9.4 (OAGI_INTERPARTICLE, EDM default estimate) above the cap 5.0, and 0.05 below the floor of a start with a component 50 times larger."""
    EdmParams = pytest.importorskip("molass_legacy.ModelParams.EdmParams").EdmParams
    usual = EdmParams(3).get_xr_per_comp_bounds(np.array([[1.63, 0.0, 0.3], [0.5, 0.0, 0.1]]))
    assert usual[2] == (0.3 * 0.02, 0.6) and usual[5] == (0.3 * 0.02, 0.6)            # the usual start keeps the usual bounds

    start = np.array([[1.0, 0.0, 9.37], [1.0, 0.0, 0.3]])
    p = EdmParams(3)
    bounds = p.get_xr_per_comp_bounds(start)
    assert bounds[2][0] <= 9.37 <= bounds[2][1]                                         # above the cap 5.0 before
    assert bounds[5][0] <= 0.3 <= bounds[5][1]
    moved = p.get_xr_per_comp_bounds(np.array([[1.0, 0.0, 6.0], [1.0, 0.0, 0.3]]))      # a later x: the bound of the first call is kept, never narrowed
    assert moved[2][1] >= bounds[2][1] and moved[2][0] <= 6.0

    weak = np.array([[1.0, 0.0, 4.8], [1.0, 0.0, 0.05]])
    weak_bounds = EdmParams(3).get_xr_per_comp_bounds(weak)
    assert weak_bounds[5][0] <= 0.05 <= weak_bounds[5][1] and weak_bounds[2][0] == 4.8 * 0.02    # the weak component's floor follows its start, the strong one is unchanged


class _FakeEghOptimizer:
    """One component (H, mu, sigma, tau), 1 baseline, 1 Rg, 2 mapping, 1 UV scale, 1 UV baseline, 2 range, 6 EGH model parameters."""
    sizes = ((1, 4), (1,), (1,), (2,), (1,), (1,), (2,), (6,))

    def split_params_simple(self, params):
        out, i = [], 0
        for s in self.sizes:
            n = int(np.prod(s))
            out.append(np.asarray(params[i:i + n]).reshape(s))
            i += n
        return out


def test_a_tiny_violation_is_not_worth_a_warning():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert warn_start_outside_bounds([-0.0007, 5, 5, 5, 5, 5], [(0.0, 10.0)] * 6) == []       # tau = -0.0007 of a width of 10 (experiment 93)
    with pytest.warns(UserWarning):
        assert len(warn_start_outside_bounds([-0.2, 5, 5, 5, 5, 5], [(0.0, 10.0)] * 6)) == 1      # 2 % of the width


def test_the_egh_model_parameters_are_left_out_and_the_others_are_named_from_the_optimizer():
    opt = _FakeEghOptimizer()
    params = np.full(18, 5.0)
    params[7] = 452.1                                      # mapping intercept
    params[17] = 400.0                                     # the last EGH model parameter
    bounds = [(0.0, 10.0)] * 18
    with pytest.warns(UserWarning) as rec:
        found = warn_start_outside_bounds(params, bounds, model="egh", optimizer=opt)
    assert [i for i, *_ in found] == [7]
    assert "mapping intercept = 452.1" in str(rec[0].message)
    with pytest.warns(UserWarning):
        assert [i for i, *_ in warn_start_outside_bounds(params, bounds, model="edm", optimizer=opt)] == [7, 17]    # another model: nothing is left out