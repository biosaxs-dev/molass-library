"""
fit_quality() carries the stance report of an upgrade (molass-library#465).
"""
import numpy as np
from molass.LowRank.FitQuality import fit_quality_impl


class _Curve:
    def __init__(self, y):
        self.y = np.asarray(y, dtype=float)

    def get_xy(self):
        return np.arange(len(self.y)), self.y

    def get_y(self, x):
        return self.y


class _Decomp:
    def __init__(self, ys, report=None):
        self.xr_ccurves = [_Curve(v) for v in ys]
        self.xr_icurve = _Curve(sum(np.asarray(v, dtype=float) for v in ys))
        if report is not None:
            self.stance_report = report


def test_stance_report_is_in_the_quality_and_its_repr():
    d = _Decomp([[0, 4, 0], [0, 1, 0]], report=["Component 2 collapsed in the upgrade: ..."])
    q = fit_quality_impl(d)
    assert q['stance_report'] == ["Component 2 collapsed in the upgrade: ..."]
    assert "Component 2 collapsed" in repr(q)


def test_no_stance_report_is_an_empty_list():
    q = fit_quality_impl(_Decomp([[0, 4, 0], [0, 1, 0]]))
    assert q['stance_report'] == [] and "collapsed" not in repr(q)
