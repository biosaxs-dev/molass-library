"""
Discoverability (molass-library#488): the Guinier window and the low-q ratio are public, and the methods that take ``frames=`` or ``ranks=``
name the method that produces the argument (a ``See also`` block, checked here so that the convention does not rot).
"""
import inspect
import math
import pytest
from molass import get_version
get_version(toml_only=True)
from molass.LowRank.Decomposition import Decomposition


def test_methods_with_frames_or_ranks_have_a_see_also_block():
    missing = []
    for name, func in inspect.getmembers(Decomposition, inspect.isfunction):
        params = inspect.signature(func).parameters
        if not name.startswith('_') and ('frames' in params or 'ranks' in params):
            if 'See also\n' not in (func.__doc__ or ''):
                missing.append(name)
    assert not missing, f"add a 'See also' block that names the method producing the argument to: {missing}"


def test_second_direction_report_names_get_component_windows():
    doc = Decomposition.second_direction_report.__doc__
    assert 'get_component_windows' in doc and 'column indices' in doc


@pytest.fixture(scope="module")
def sample3():
    from molass_data import SAMPLE3
    from molass.DataObjects import SecSaxsData as SSD
    return SSD(SAMPLE3).trimmed_copy().corrected_copy()


def test_rg_info_gives_the_window_behind_each_rg(sample3):
    decomp = sample3.quick_decomposition(1)
    info = decomp.get_rg_info()
    assert len(info) == 1
    entry, rg = info[0], decomp.get_rgs()[0]
    assert entry['component'] == 0 and entry['rank'] == 1
    assert entry['Rg'] == rg
    assert entry['min_q'] < entry['max_q']
    assert entry['n_points'] > 2
    assert entry['qrg_max'] == pytest.approx(entry['max_q'] * entry['Rg'])
    assert entry['start'] is not None and entry['start'] < entry['stop']
    assert entry['rg_source'] in ('legacy', 'legacy_relaxed', 'denss', 'fallback')
    assert 0 <= entry['score'] <= 1 and isinstance(entry['low_score'], bool)


def test_rg_info_follows_the_ranks(sample3):
    decomp = sample3.quick_decomposition(1)
    with decomp.using_ranks([2]):
        assert decomp.get_rg_info()[0]['rank'] == 2
    assert decomp.get_rg_info()[0]['rank'] == 1


def test_options_carry_the_low_q_ratio_and_the_threshold(sample3):
    from molass.Decompose.Recommend import low_q_suppression_ratio, LOWQ_SUPPRESSION_THRESHOLD
    opts = sample3.recommend_decomposition_options()
    ratio = sample3.low_q_suppression_ratio()
    assert ratio is not None and math.isfinite(ratio)
    assert opts.info['low_q_ratio'] == pytest.approx(ratio)
    assert opts.info['low_q_threshold'] == LOWQ_SUPPRESSION_THRESHOLD
    assert low_q_suppression_ratio(sample3.xr) == pytest.approx(ratio)
    assert ('ranks' in opts) == (ratio < LOWQ_SUPPRESSION_THRESHOLD)
    assert 'info' not in opts                                      # an attribute, not a key: quick_decomposition(**opts) is unchanged
    assert opts.copy().info == opts.info


def test_no_ratio_without_the_interparticle_test(sample3):
    from molass.Decompose.Recommend import recommend_decomposition_options
    opts = recommend_decomposition_options(sample3.xr, detect_interparticle=False)
    assert opts.info == {}
