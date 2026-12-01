"""Curve.peak_shape() / ssd.xr.peak_shape(): the model-free main-peak shape summary (molass-library#431)."""
import numpy as np
import pytest

from molass.DataObjects.Curve import Curve
from molass.Peaks.PeakShape import PeakShape

X = np.arange(400, dtype=float)
RNG = np.random.default_rng(431)
NOISE = RNG.normal(0.0, 0.002, X.shape)


def two_sided(mu, s_front, s_back, h=1.0):
    """A peak with different front and back widths: As = s_back / s_front exactly, at every level."""
    return np.where(X < mu, h * np.exp(-0.5 * ((X - mu) / s_front) ** 2),
                    h * np.exp(-0.5 * ((X - mu) / s_back) ** 2))


def shape_of(y):
    return Curve(X, y, type='i').peak_shape()


def test_a_symmetric_peak_reads_symmetric():
    shape = shape_of(two_sided(150, 12, 12) + NOISE)
    assert isinstance(shape, PeakShape)
    assert shape['apex'] == pytest.approx(150, abs=2)
    assert shape['height'] == pytest.approx(1.0, abs=0.05)
    assert shape['snr'] > 20
    assert shape['As50'] == pytest.approx(1.0, abs=0.1)
    assert shape['As10'] == pytest.approx(1.0, abs=0.1)
    assert abs(shape['skewness']) < 0.1
    assert shape['width50'] == pytest.approx(2 * np.sqrt(2 * np.log(2)) * 12, rel=0.1)
    assert repr(shape).startswith("main peak shape: apex x=")


def test_a_fronting_peak_reads_fronting():
    shape = shape_of(two_sided(150, 30, 16) + NOISE)     # slow rise, sharp fall: As = 16/30
    assert shape['As50'] == pytest.approx(16 / 30, abs=0.05)
    assert shape['As10'] == pytest.approx(16 / 30, abs=0.05)
    assert shape['skewness'] < -0.2


def test_a_one_frame_spike_is_not_taken_as_the_apex():
    y = two_sided(150, 12, 12) + NOISE
    y[288] += 2.0       # taller than the peak (20170226/Sugiyama has such a spike at frame 288)
    shape = shape_of(y)
    assert shape['apex'] == pytest.approx(150, abs=2)
    assert shape['height'] == pytest.approx(1.0, abs=0.05)


def test_the_window_stops_at_the_valley_to_a_neighbouring_peak():
    shape = shape_of(two_sided(120, 10, 10) + two_sided(250, 10, 10, 0.5) + NOISE)
    assert shape['apex'] == pytest.approx(120, abs=2)
    assert 150 < shape['window'][1] < 250        # the valley, not the data end
    assert shape['window'][0] == X[0]
    assert shape['As50'] == pytest.approx(1.0, abs=0.1)     # the neighbour does not inflate the back width


def test_overlapping_peaks_give_none_where_the_level_is_not_reached():
    # the valley between the peaks stays above 10 % of the main height: As10 is unreadable, As50 is not
    shape = shape_of(two_sided(120, 10, 10) + two_sided(160, 10, 10, 0.8) + NOISE)
    assert shape['As50'] is not None
    assert shape['As10'] is None and shape['width10'] is None and shape['skewness'] is None
    assert "As10 -" in repr(shape)


def test_a_flat_curve_gives_no_shape_values():
    shape = shape_of(np.zeros_like(X))
    assert shape['As50'] is None and shape['As10'] is None and shape['skewness'] is None


def test_the_xr_data_shorthand_delegates_to_the_default_icurve():
    from molass.DataObjects.XrData import XrData
    qv = np.linspace(0.01, 0.3, 30)
    profile = np.exp(-qv * 10)
    M = np.outer(profile, two_sided(150, 30, 16) + NOISE)
    xr = XrData(M, qv, X.copy())
    shape = xr.peak_shape()
    assert shape == xr.get_icurve().peak_shape()
    assert shape['As50'] == pytest.approx(16 / 30, abs=0.05)
