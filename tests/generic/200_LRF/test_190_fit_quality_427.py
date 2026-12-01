"""fit_quality(): the verdict ('ok'/'poor'/'failed') and the upgrade() warning (molass-library#427)."""
import warnings
from types import SimpleNamespace

import numpy as np
import pytest

from molass.LowRank.FitQuality import (
    FitQuality, fit_quality_impl, relative_residual, warn_if_poor_fit,
    POOR_RESIDUAL, POOR_RESIDUAL_RATIO,
)

X = np.arange(300, dtype=float)
RNG = np.random.default_rng(427)


def gauss(mu, sigma, h=1.0):
    return h * np.exp(-0.5 * ((X - mu) / sigma) ** 2)


TRUE_CY = [gauss(100, 10), gauss(180, 12, 0.5)]
Y = np.sum(TRUE_CY, axis=0) + RNG.normal(0.0, 0.01, X.shape)    # the noise keeps the source residual > 0


class _Curve:
    def __init__(self, y):
        self._y = np.asarray(y, dtype=float)

    def get_xy(self):
        return X, self._y

    def get_y(self, x=None):
        return self._y


def _decomp(cy_list, source=None, model='edm'):
    return SimpleNamespace(xr_icurve=_Curve(Y),
                           xr_ccurves=[_Curve(cy) for cy in cy_list],
                           source_decomp=source, model=model)


SOURCE = _decomp(TRUE_CY, model='egh')
# fits only the first peak (the second component is kept well above the collapse ratio 0.05)
POOR = _decomp([TRUE_CY[0], 0.2 * TRUE_CY[1]], source=SOURCE)


def test_a_good_fit_without_a_source_is_ok():
    quality = fit_quality_impl(_decomp(TRUE_CY, model='egh'))
    assert isinstance(quality, FitQuality)
    assert quality['verdict'] == 'ok' and quality['finite']
    assert quality['rel_residual'] < 0.05
    assert quality['source_rel_residual'] is None and quality['residual_ratio'] is None
    assert quality['height_ratios'] is None
    assert repr(quality).startswith("fit quality: ok (")


def test_a_good_upgrade_is_ok_with_the_source_numbers():
    quality = fit_quality_impl(_decomp([1.05 * cy for cy in TRUE_CY], source=SOURCE))
    assert quality['verdict'] == 'ok'
    assert quality['residual_ratio'] == pytest.approx(
        quality['rel_residual'] / quality['source_rel_residual'])
    assert quality['height_ratios'] == pytest.approx([1.05, 1.05])


def test_a_much_worse_upgrade_is_poor():
    quality = fit_quality_impl(POOR)
    assert quality['verdict'] == 'poor'
    assert quality['rel_residual'] >= POOR_RESIDUAL
    assert quality['residual_ratio'] >= POOR_RESIDUAL_RATIO
    assert quality['height_ratios'] == pytest.approx([1.0, 0.2])
    assert repr(quality).startswith("fit quality: poor (")


def test_a_collapsed_or_non_finite_fit_is_failed():
    collapsed = fit_quality_impl(_decomp([TRUE_CY[0], 0.001 * TRUE_CY[1]], source=SOURCE))
    assert collapsed['verdict'] == 'failed' and collapsed['finite']
    non_finite = fit_quality_impl(_decomp([TRUE_CY[0], np.full_like(X, np.nan)], source=SOURCE))
    assert non_finite['verdict'] == 'failed' and not non_finite['finite']
    assert np.isnan(non_finite['rel_residual']) and np.isnan(non_finite['height_ratios'][1])


def test_warn_if_poor_fit_warns_only_for_poor_or_failed_and_skips_non_decompositions():
    with pytest.warns(UserWarning, match="fit quality: poor"):
        quality = warn_if_poor_fit(POOR)
    assert quality['verdict'] == 'poor'
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert warn_if_poor_fit(_decomp(TRUE_CY))['verdict'] == 'ok'
        assert warn_if_poor_fit("not a decomposition") is None
        assert warn_if_poor_fit(SimpleNamespace()) is None


def test_upgrade_warns_when_the_new_fit_is_poor(monkeypatch):
    from molass.LowRank.Decomposition import Decomposition
    import molass.SEC.ModelFactory as factory

    class Model:
        def optimize_decomposition(self, decomposition, **kwargs):
            return POOR
    monkeypatch.setattr(factory, "create_model", lambda model, debug=False: Model())
    with pytest.warns(UserWarning, match="EDM fit is poor") as caught:
        result = Decomposition.upgrade(SimpleNamespace(), "EDM")
    assert result is POOR
    message = str(caught[0].message)
    assert "fit quality: poor" in message and "fit_quality()" in message


def test_relative_residual_definition():
    assert relative_residual(TRUE_CY, np.sum(TRUE_CY, axis=0)) == 0.0
    assert relative_residual([np.zeros_like(X)], Y) == pytest.approx(1.0)
