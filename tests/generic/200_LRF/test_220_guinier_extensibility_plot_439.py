"""Decomposition.plot_guinier_extensibility() (molass-library#439): the lower-q bend of the Guinier plot at rank 1 and rank 2, side by side. Simulated data; no local data."""
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest

from molass.LowRank.RecommendRanks import guinier_depth, guinier_depth_details


def _decomp():
    import molass
    from molass.Testing import simulate_tiny
    molass.set_progress(False)
    return simulate_tiny().trimmed_copy().corrected_copy().quick_decomposition(num_components=1, proportions=[1])


@pytest.mark.fast
def test_guinier_depth_details_agree_with_guinier_depth():
    q = np.linspace(0.008, 0.3, 400)
    I = np.exp(-(q * 30.0) ** 2 / 3) * (1 - 0.05 * np.exp(-(q / 0.015) ** 2))
    d = guinier_depth_details(q, I)
    assert (d['Rg'], d['D']) == guinier_depth(q, I) and d['D'] < 0 and d['ref'].sum() >= 6 and d['low'].sum() >= 5
    assert guinier_depth_details(q[q > 0.1], I[q > 0.1]) is None and guinier_depth(q[q > 0.1], I[q > 0.1]) is None


@pytest.mark.fast
def test_the_plot_shows_rank_1_and_rank_2_without_changing_the_decomposition():
    d = _decomp()
    before = d.xr_ranks
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = d.plot_guinier_extensibility()
    try:
        assert d.xr_ranks == before
        assert result.axes.shape == (1, 2) and set(result.stats[0]) == {1, 2}
        for r in (1, 2):
            s = result.stats[0][r]
            assert s is None or (np.isfinite(s['Rg']) and np.isfinite(s['D']))
        assert "component 1, rank 2" in result.axes[0, 1].get_title()
    finally:
        result.close()


@pytest.mark.fast
def test_the_arguments_are_checked():
    d = _decomp()
    with pytest.raises(ValueError, match="not in 0..0"):
        d.plot_guinier_extensibility(component=3)
    with pytest.raises(ValueError, match="1 and 2"):
        d.plot_guinier_extensibility(ranks=(3,))
