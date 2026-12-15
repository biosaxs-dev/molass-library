"""
The analyst's stance (Copilot/DEFAULTS_PRINCIPLES.md): recording, the default-on proportions prior, and the P4 messages of an upgrade.
"""
import warnings
import numpy as np
import pytest
from molass.LowRank import Stance as S


class _Curve:
    def __init__(self, y):
        self.y = np.asarray(y, dtype=float)

    def get_xy(self):
        return np.arange(len(self.y)), self.y


class _Decomp:
    model = 'egh'

    def __init__(self, ys, y=None, stance=None):
        self.xr_ccurves = [_Curve(v) for v in ys]
        self.xr_icurve = _Curve(sum(np.asarray(v, dtype=float) for v in ys) if y is None else y)
        self.stance = stance or {}


def test_make_stance_records_what_was_given():
    assert S.make_stance() == {}
    st = S.make_stance(3, [8, 0.7, 1.3])
    assert st['num_components'] == {'value': 3, 'source': 'analyst'}
    assert st['proportions']['source'] == 'analyst' and 'xr_peakpositions' not in st


def test_only_analyst_proportions_turn_the_prior_on():
    d = _Decomp([[1, 3, 1], [0, 1, 0]], y=[1, 4.2, 1])
    kw = {}
    assert S.resolve_prior(d, kw) is False and kw == {}
    d.stance = S.make_stance(proportions=[4, 1], source='recommended')
    assert S.resolve_prior(d, kw) is False
    d.stance = S.make_stance(proportions=[4, 1])
    assert S.resolve_prior(d, kw) is True
    assert np.allclose(kw['proportions_target'], [0.8, 0.2]) and kw['proportions_weight'] > 0
    kw = {'proportions_tolerance': None}
    assert S.resolve_prior(d, kw) is False
    kw = {'proportions_weight': 0}
    assert S.resolve_prior(d, kw) is False


def test_weight_follows_the_tolerance():
    d = _Decomp([[1, 3, 1], [0, 1, 0]], y=[1, 4.2, 1], stance=S.make_stance(proportions=[4, 1]))
    k1, k2 = {'proportions_tolerance': 0.03}, {'proportions_tolerance': 0.06}
    S.resolve_prior(d, k1)
    S.resolve_prior(d, k2)
    assert k1['proportions_weight'] == pytest.approx(4 * k2['proportions_weight'])


def test_check_upgrade_reports_vanished_component_and_cost_once():
    src = _Decomp([[0, 4, 0], [0, 1, 0]], stance=S.make_stance(proportions=[4, 1]))
    bad = _Decomp([[0, 5, 0], [0, 0.01, 0]], y=[0, 5, 0])
    bad.model = 'edm'
    with pytest.warns(UserWarning) as rec:
        msgs = S.check_upgrade(src, bad, prior_on=True)
    assert len(rec) == 1
    text = " ".join(msgs)
    assert "does not carry the stated proportions" in text and "component 2" in text.lower() and "collapsed" in text


def test_a_component_that_moved_onto_another_peak_is_reported():
    x = np.arange(40.0)
    g = lambda mu, h: h * np.exp(-((x - mu) ** 2) / 8.0)
    src = _Decomp([g(10, 1.0), g(30, 0.2)])
    moved = _Decomp([g(10, 1.0), g(11, 0.2)], y=g(10, 1.0) + g(30, 0.2))
    moved.model = 'edm'
    stayed = _Decomp([g(10, 1.0), g(29, 0.2)], y=g(10, 1.0) + g(30, 0.2))
    stayed.model = 'edm'
    with pytest.warns(UserWarning, match="Component 2 moved in the upgrade: its peak is at frame 11 instead of 30"):
        S.check_upgrade(src, moved, prior_on=False)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert S.displaced_components(src, stayed) == []


def test_check_upgrade_is_silent_when_the_stance_is_honored():
    src = _Decomp([[0, 4, 0], [0, 1, 0]], stance=S.make_stance(proportions=[4, 1]))
    ok = _Decomp([[0, 4.1, 0], [0, 0.9, 0]], y=[0, 5, 0])
    ok.model = 'edm'
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert S.check_upgrade(src, ok, prior_on=True) == []
