"""
recommend_decomposition_options() says why (molass-library#433): ``opts.reasons``, an attribute of a dict subclass,
so that the keys and ``quick_decomposition(**opts)`` are unchanged.
"""
import pytest
from molass import get_version
get_version(toml_only=True)
from molass.Decompose.Recommend import RecommendedOptions, confirm_peaks, restrict_to_confirmed


@pytest.fixture(scope="module")
def sample1():
    from molass_data import SAMPLE1
    from molass.DataObjects import SecSaxsData as SSD
    return SSD(SAMPLE1).trimmed_copy().corrected_copy()


@pytest.fixture(scope="module")
def sample3():
    from molass_data import SAMPLE3
    from molass.DataObjects import SecSaxsData as SSD
    return SSD(SAMPLE3).trimmed_copy().corrected_copy()


def test_separated_peaks_give_one_sentence_naming_the_frames(sample1):
    opts = sample1.recommend_decomposition_options()
    assert isinstance(opts, RecommendedOptions) and isinstance(opts, dict)
    assert 'reasons' not in opts                                   # an attribute, not a key: quick_decomposition(**opts) is unchanged
    assert len(opts.reasons) == 1
    assert str(opts['xr_peakpositions']) in opts.reasons[0]
    assert opts.explain() == opts.reasons[0]


def test_a_single_overlapping_cluster_says_that_proportions_is_trivial(sample3):
    opts = sample3.recommend_decomposition_options()
    assert opts['num_components'] == 1 and opts['proportions'] == [1]
    assert "trivial" in opts.reasons[0] and "whole curve" in opts.reasons[0]
    ranks_reason = [r for r in opts.reasons if r.startswith("ranks=")]
    assert ('ranks' in opts) == bool(ranks_reason)
    if ranks_reason:
        assert "Guinier" in ranks_reason[0]


def test_no_peak_found_is_a_labelled_fallback(sample1, monkeypatch):
    import molass.Peaks.EghPeeler as peeler
    monkeypatch.setattr(peeler, "egh_peel", lambda x, y, *a, **k: [])
    opts = sample1.recommend_decomposition_options()
    assert opts == {'num_components': 2, 'proportions': [1, 1]}
    assert "no peak found" in opts.reasons[0] and "fallback" in opts.reasons[0]


def test_an_equal_area_split_of_several_components_is_called_less_certain(sample1, monkeypatch):
    import molass.Peaks.EghPeeler as peeler
    # (height, mu, sigma, tau) of three EGH peaks, the first two close together
    fake = [(1.0, 100.0, 5.0, 0.0), (1.0, 108.0, 5.0, 0.0), (1.0, 200.0, 5.0, 0.0)]
    monkeypatch.setattr(peeler, "egh_peel", lambda x, y, *a, **k: fake)
    opts = sample1.recommend_decomposition_options()
    assert opts['num_components'] == 2 and 'proportions' in opts
    assert "3 EGH peaks" in opts.reasons[0] and "less certain" in opts.reasons[0]


def test_leaving_out_unconfirmed_peaks_adds_a_sentence_and_keeps_the_class():
    detected = [500, 562, 648, 758, 827, 871, 1103]
    opts = RecommendedOptions({'num_components': 7, 'xr_peakpositions': detected, 'ranks': [2] * 7},
                              reasons=["7 well-separated peak(s)"])
    restricted = restrict_to_confirmed(opts, confirm_peaks(detected, [561, 648, 760, 825, 878]))
    assert isinstance(restricted, RecommendedOptions)
    assert restricted.reasons[0] == "7 well-separated peak(s)" and len(restricted.reasons) == 2
    assert "[500, 1103]" in restricted.reasons[1]
    assert opts.reasons == ["7 well-separated peak(s)"] and opts['num_components'] == 7      # the input is left alone


def test_copy_keeps_the_reasons_and_the_options_stay_usable():
    opts = RecommendedOptions({'num_components': 1}, reasons=["a"])
    assert opts.copy().reasons == ["a"]
    assert dict(opts) == {'num_components': 1}
    import copy, pickle
    assert copy.deepcopy(opts).reasons == ["a"]
    assert pickle.loads(pickle.dumps(opts)).reasons == ["a"]
