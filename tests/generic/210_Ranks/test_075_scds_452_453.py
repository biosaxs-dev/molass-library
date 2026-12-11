"""
    molass-library#452 and #453: compute_scds() on a decomposition made with proportions, and on SAMPLE4 (three
    closely spaced components, one of them very narrow). Bundled data only; each test takes 20-60 s.
"""
import numpy as np
import pytest
from molass import get_version
get_version(toml_only=True)     # to ensure that the current repository is used


def _corrected(sample):
    from molass.DataObjects import SecSaxsData as SSD
    return SSD(sample).trimmed_copy().corrected_copy()


def test_scds_of_a_decomposition_made_with_proportions_452():
    from molass_data import SAMPLE1
    decomposition = _corrected(SAMPLE1).quick_decomposition(num_components=2, proportions=[1, 1])
    scds = decomposition.compute_scds()         # was: TypeError, xr_icurve.max_y is None
    assert len(scds) == decomposition.num_components
    assert all(np.isfinite(scds))


def test_scds_of_three_components_with_a_narrow_one_453():
    from molass_data import SAMPLE4
    decomposition = _corrected(SAMPLE4).quick_decomposition(num_components=3)
    with pytest.warns(UserWarning, match="dropped small-area components"):      # #458
        scds = decomposition.compute_scds()         # was: ValueError, m must be > k
    assert len(scds) == 3
    assert np.isnan(scds[0])                    # the narrow, small component 1 is not evaluated
    assert all(np.isfinite(scds[1:]))
    # the first component peaks at frame 80: its range stays around the peak
    start, stop = decomposition.get_xr_components()[0].compute_range(0.7)
    assert 65 <= start <= 80 <= stop <= 95


def test_scds_of_four_components_are_one_per_component_453():
    from molass_data import SAMPLE4
    from molass.Backward.RankEstimator import scd_to_rank
    decomposition = _corrected(SAMPLE4).quick_decomposition(num_components=4)
    scds = decomposition.compute_scds()
    assert len(scds) == 4                       # was: 2 values for 4 components, not attributable
    assert [scd_to_rank(s) for s in scds if np.isnan(s)] == [1] * int(np.isnan(scds).sum())
