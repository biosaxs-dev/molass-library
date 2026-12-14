"""
The default fronting mode can be changed from the environment (MOLASS_FRONTING) to try another default in the GUI or a notebook;
a recipe's recorded flags and an explicit mode are not affected (molass-researcher experiment 79).
"""
import pytest
from molass.Rigorous import FrontingPolicy as FP


class _Curve:
    model = 'egh'

    def __init__(self, sigma, tau):
        self._p = (1.0, 100.0, sigma, tau)

    def get_params(self):
        return self._p


class _Decomp:
    def __init__(self, taus):
        self.xr_ccurves = [_Curve(20.0, t) for t in taus]
        self.num_components = len(taus)
        self.fronting_flags = None


def test_default_is_auto_and_follows_the_egh_fit(monkeypatch):
    monkeypatch.delenv(FP.DEFAULT_MODE_VARIABLE, raising=False)
    assert FP.default_mode() == 'auto'
    assert FP.resolve_fronting(_Decomp([-6.0, 0.0])) == [True, False]


def test_environment_allow_frees_every_component(monkeypatch):
    monkeypatch.setenv(FP.DEFAULT_MODE_VARIABLE, 'allow')
    assert FP.resolve_fronting(_Decomp([-6.0, 0.0])) == [True, True]


def test_environment_forbid_and_unknown_values(monkeypatch):
    monkeypatch.setenv(FP.DEFAULT_MODE_VARIABLE, 'Forbid')
    assert FP.resolve_fronting(_Decomp([-6.0, 0.0])) == [False, False]
    monkeypatch.setenv(FP.DEFAULT_MODE_VARIABLE, 'legacy')       # not a default mode: ignored
    assert FP.default_mode() == 'auto'


def test_recorded_flags_and_explicit_modes_win(monkeypatch):
    monkeypatch.setenv(FP.DEFAULT_MODE_VARIABLE, 'allow')
    d = _Decomp([-6.0, 0.0])
    d.fronting_flags = [True, False]
    assert FP.resolve_fronting(d) == [True, False]
    assert FP.resolve_fronting(_Decomp([-6.0, 0.0]), 'forbid') == [False, False]
