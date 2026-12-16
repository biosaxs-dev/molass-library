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
