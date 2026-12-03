"""peak_truncation(): is a peak cut by the start or the end of the data? (molass-library#436) Synthetic curves and a simulated decomposition; no local data."""
import warnings

import numpy as np
import pytest

from molass.DataObjects.Curve import Curve
from molass.Peaks.Truncation import PeakTruncation
from molass.LowRank.Rank2Report import truncation_findings

X = np.arange(400, dtype=float)
NOISE = np.random.default_rng(436).normal(0.0, 0.002, X.shape)


def gauss(mu, s, h=1.0):
    return h * np.exp(-0.5 * ((X - mu) / s) ** 2)


def truncation_of(y):
    return Curve(X, y + NOISE, type='i').peak_truncation()


@pytest.mark.fast
def test_a_peak_cut_at_65_percent_of_its_height_is_flagged_at_the_end():
    cut = X <= 250 + 30 * np.sqrt(2 * np.log(1 / 0.65))
    t = Curve(X[cut], gauss(250, 30)[cut] + NOISE[cut], type='i').peak_truncation()
    assert isinstance(t, PeakTruncation) and t['truncated_end'] and not t['truncated_start']
    assert 0.65 < t['end'] < 0.85 and "ends inside the last peak" in t.messages[-1] and "truncated_end" in repr(t)    # the mean of the last 10 frames is above the last frame (0.65)


@pytest.mark.fast
def test_a_peak_that_reaches_its_foot_is_not_flagged_and_a_cut_start_is():
    t = truncation_of(gauss(200, 20))
    assert not t['truncated_start'] and not t['truncated_end'] and t.messages == [] and "not truncated" in repr(t)
    cut = X >= 150                                                # the data start at the apex of a peak at 150
    t0 = Curve(X[cut], gauss(150, 20)[cut] + NOISE[cut], type='i').peak_truncation()
    assert t0['truncated_start'] and not t0['truncated_end'] and "start inside the first peak" in t0.messages[0]


@pytest.mark.fast
def test_the_last_of_two_peaks_is_the_one_that_is_compared():
    y = gauss(100, 15) + gauss(300, 15, h=0.3)
    cut = X <= 305                                                # the small second peak is cut at its apex region, the big first one is complete
    t = Curve(X[cut], y[cut] + NOISE[cut], type='i').peak_truncation()
    assert t['truncated_end'] and not t['truncated_start']


@pytest.mark.fast
def test_a_flat_or_short_curve_is_not_flagged():
    assert truncation_of(np.zeros(len(X)))['truncated_end'] is False
    short = Curve(X[:20], gauss(10, 3)[:20], type='i').peak_truncation()
    assert short['start'] is None and not short['truncated_start'] and not short['truncated_end']


@pytest.mark.fast
def test_the_rank2_finding_needs_the_peak_window_to_reach_the_cut_edge():
    t = PeakTruncation(start=0.02, end=0.65, truncated_start=False, truncated_end=True, edge_frames=10, threshold=0.2)
    assert [f.code for f in truncation_findings(t, (300, 357), 357)] == ['truncated_end']
    assert truncation_findings(t, (100, 200), 357) == []         # another component, far from the cut end
    assert truncation_findings(None, (300, 357), 357) == []


@pytest.mark.fast
def test_the_second_direction_report_notes_a_window_that_reaches_the_cut_end():
    import molass
    from molass.Testing import simulate_tiny
    molass.set_progress(False)
    d = simulate_tiny().trimmed_copy().corrected_copy().quick_decomposition(num_components=1, proportions=[1])
    flagged = PeakTruncation(start=0.0, end=0.65, truncated_start=False, truncated_end=True, edge_frames=10, threshold=0.2)
    n = d.xr.M.shape[1]
    d.xr.peak_truncation = lambda: flagged
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        reaches = d.second_direction_report(frames=(0, n))
        stops_early = d.second_direction_report(frames=(0, n - 30))
    assert any("ends inside the last peak" in note for note in reaches['notes'])
    assert not any("ends inside the last peak" in note for note in stops_early['notes'])
