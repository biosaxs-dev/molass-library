"""molass-library#455: the half-height width check of a one-peak mapping (recorded and warned about; used only when APPLY_WIDTH_CHECK)."""
import warnings
import numpy as np
import pytest
from molass.DataObjects.Curve import Curve
import molass.Mapping.SimpleMapper as sm

X = np.arange(2000.0)


def gauss(mu, sigma):
    return np.exp(-0.5 * ((X - mu) / sigma) ** 2)


def test_half_height_span_of_a_gaussian_is_2_355_sigma():
    left, right = sm.half_height_span(Curve(X, gauss(1000, 18) + 0.5, type='i'), 1000)
    assert right - left == pytest.approx(2.3548 * 18, rel=0.01)
    assert 0.5 * (left + right) == pytest.approx(1000, abs=0.1)


def test_half_height_span_is_none_when_the_peak_runs_into_the_edge():
    assert sm.half_height_span(Curve(X, gauss(5, 40), type='i'), 5) is None


def test_width_check_gives_the_mapping_through_the_half_height_points():
    xr = Curve(X, gauss(1000, 20), type='i')
    uv = Curve(X, gauss(0.5 * 1000 + 300, 10), type='i')            # UV = 0.5 * XR + 300
    wc = sm.one_peak_width_check(xr, 1000, uv, 800, slope=1.2)
    assert wc["width_slope"] == pytest.approx(0.5, rel=0.01)
    assert wc["slope"] == pytest.approx(0.5, rel=0.01) and wc["intercept"] == pytest.approx(300, abs=1)
    assert wc["disagrees"] and wc["disagreement"] == pytest.approx(2.4, rel=0.02)
    assert not sm.one_peak_width_check(xr, 1000, uv, 800, slope=0.55)["disagrees"]


def broad_hump_pair():
    rng = np.random.default_rng(0)       # an XR EGH fit that follows a broad hump: slope 0.455 instead of about 1 (20200630_1)
    xr = Curve(X, gauss(1016, 18) + 0.3 * gauss(1000, 150) + rng.normal(0, 0.003, 2000), type='i')
    uv = Curve(X, gauss(1017, 18) + rng.normal(0, 0.003, 2000), type='i')
    return xr, uv, [int(np.argmax(xr.y))], [int(np.argmax(uv.y))]


def test_disagreeing_one_peak_mapping_is_recorded_and_warned_about_but_kept_by_default():
    xr, uv, xp, up = broad_hump_pair()
    with pytest.warns(UserWarning, match="half-height widths"):
        m = sm.estimate_mapping_for_matching_peaks(xr, xp, uv, up)
    assert m.width_check["disagrees"] and m.width_check["alt_better"]
    assert m.slope == pytest.approx(m.width_check["egh_slope"]) and m.slope < 0.6


def test_disagreeing_one_peak_mapping_is_replaced_when_the_switch_is_on(monkeypatch):
    xr, uv, xp, up = broad_hump_pair()
    monkeypatch.setattr(sm, "APPLY_WIDTH_CHECK", True)
    with pytest.warns(UserWarning, match="It is used"):
        m = sm.estimate_mapping_for_matching_peaks(xr, xp, uv, up)
    assert m.slope == pytest.approx(m.width_check["slope"]) and m.slope > 0.75
