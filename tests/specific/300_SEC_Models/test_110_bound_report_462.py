"""
bound_report (molass-library#462): parameters on a bound that the library sets, and what the data remainder wants.
"""
import numpy as np
from molass.LowRank import BoundReport as BR


class _Curve:
    def __init__(self, x, y, model, params):
        self._x, self._y, self.model, self._p = x, y, model, params

    def get_xy(self):
        return self._x, self._y

    def get_params(self):
        return self._p


class _Decomp:
    fronting_flags = None

    def __init__(self, x, y, ccurves):
        self.xr_icurve = _Curve(x, y, 'icurve', None)
        self.xr_ccurves = ccurves


def _egh_curve(x, h, mu, s, t, model='egh'):
    return _Curve(x, BR._egh(x, h, mu, s, t), model, (h, mu, s, t))


X = np.arange(0.0, 400.0)


def _two_peak_data():
    # peak 1 symmetric, peak 2 strongly fronting (tau < 0): the second component of experiment 79
    return BR._egh(X, 1.0, 120, 14, 0.0) + BR._egh(X, 0.25, 270, 22, -25.0)


def test_egh_component_that_may_not_front_is_reported_with_the_remainder_hint():
    y = _two_peak_data()
    d = _Decomp(X, y, [_egh_curve(X, 1.0, 120, 14, 0.0), _egh_curve(X, 0.25, 262, 22, 0.0)])
    report = BR.bound_report(d, fronting_flags=[False, False])
    names = [(e['component'], e['parameter']) for e in report.entries]
    assert (1, 'tau') in names and (2, 'tau') in names
    second = [e for e in report.entries if e['component'] == 2][0]
    assert "wants to front" in second['hint']


def test_nothing_is_reported_when_fronting_is_allowed():
    y = _two_peak_data()
    d = _Decomp(X, y, [_egh_curve(X, 1.0, 120, 14, 0.0), _egh_curve(X, 0.25, 262, 22, -25.0)])
    assert not BR.bound_report(d, fronting_flags=[True, True])


def test_edm_floor_and_pinned_b():
    y = _two_peak_data()
    params = lambda b, cinj: (0.0, 1.0, 0.2, b, 0.5, 0.01, cinj)
    cs = [_Curve(X, BR._egh(X, 1.0, 120, 14, 0.0), 'edm', params(0.0, 1.0)), _Curve(X, BR._egh(X, 0.001, 270, 22, 0.0), 'edm', params(0.0, 0.05))]
    report = BR.bound_report(_Decomp(X, y, cs), fronting_flags=[False, False])
    found = {(e['component'], e['parameter']) for e in report.entries}
    assert (2, 'c_inj') in found and (2, 'b') in found and (1, 'c_inj') not in found


def test_sdm_is_not_covered():
    d = _Decomp(X, _two_peak_data(), [_Curve(X, X * 0.0, 'sdm', (1, 2, 3, 4))])
    assert not BR.bound_report(d)
