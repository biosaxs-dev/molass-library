"""
decomp.diagnostics() / ssd.diagnostics() (molass-library#491): the reports that apply to the object now, with the call filled in, a status, and
with run=True the headlines side by side and the disagreements between them. The object is never changed.
"""
import pytest
from molass import get_version
get_version(toml_only=True)
from molass.Diagnostics import Diagnostic, Headline, register, unregister, _find_disagreements


@pytest.fixture(scope="module")
def sample3():
    from molass_data import SAMPLE3
    from molass.DataObjects import SecSaxsData as SSD
    return SSD(SAMPLE3).trimmed_copy().corrected_copy()


@pytest.fixture(scope="module")
def decomp(sample3):
    return sample3.quick_decomposition(1)


def rows_of(menu):
    return {row['name']: row for row in menu.rows}


def test_the_menu_of_a_rank_1_decomposition_fills_in_the_window_and_hides_the_rank_2_report(decomp):
    rows = rows_of(decomp.diagnostics())
    assert rows['second_direction_report']['calls'] == ["decomp.second_direction_report(frames=decomp.get_component_windows()[0])"]
    assert rows['recommend_ranks']['status'] == 'applicable'
    assert rows['ranks_hint']['reason'] is None
    assert "no component has rank 2" in rows['rank2_report']['reason'] and rows['rank2_report']['calls'] == []
    assert "not applicable" in str(decomp.diagnostics()) and "decomp.get_rg_info()" in str(decomp.diagnostics())


def test_the_rank_2_report_appears_after_the_ranks_are_set(sample3):
    decomp = sample3.quick_decomposition(1)
    with decomp.using_ranks([2]):
        assert rows_of(decomp.diagnostics())['rank2_report']['reason'] is None
    assert rows_of(decomp.diagnostics())['rank2_report']['reason'] is not None


def test_a_menu_of_several_components_has_one_call_per_component():
    from molass_data import SAMPLE1
    from molass.DataObjects import SecSaxsData as SSD
    decomp = SSD(SAMPLE1).trimmed_copy().corrected_copy().quick_decomposition(2)
    calls = rows_of(decomp.diagnostics())['second_direction_report']['calls']
    assert calls == [f"decomp.second_direction_report(frames=decomp.get_component_windows()[{k}])" for k in range(2)]


def test_run_gives_headlines_per_component_caches_and_does_not_change_the_decomposition(sample3):
    decomp = sample3.quick_decomposition(1)
    before = (decomp.xr_ranks, decomp.rank2_method)
    menu = decomp.diagnostics(run=True)
    assert (decomp.xr_ranks, decomp.rank2_method) == before
    heads = menu.headlines
    assert heads['second_direction_report'][0].component == 0 and "SNR2" in heads['second_direction_report'][0].text
    assert heads['recommend_ranks'][0].text in ('recommended', 'possible', 'rank 1', 'undetermined')
    assert "ranks hint" in heads['ranks_hint'][0].text or "no ranks hint" in heads['ranks_hint'][0].text
    assert "Headlines" in str(menu)
    assert rows_of(decomp.diagnostics())['recommend_ranks']['status'] == 'already computed (cached)'


def test_a_registered_report_shows_up_and_a_disagreement_is_flagged(decomp):
    register(Diagnostic('always_no', 'decomposition', "a test report that is against rank 2", calls=lambda d: ["decomp.always_no()"],
                        run=lambda d: [Headline("no", 0, False)]))
    try:
        menu = decomp.diagnostics(run=True)
        assert rows_of(menu)['always_no']['calls'] == ["decomp.always_no()"]
        votes_for = [h for heads in menu.headlines.values() for h in heads if h.supports_rank2]
        assert bool(votes_for) == bool(menu.disagreements)                     # a report for rank 2 and always_no against it
        if menu.disagreements:
            assert "always_no" in menu.disagreements[0] and menu.disagreements[0].startswith("component 0")
    finally:
        unregister('always_no', 'decomposition')
    assert 'always_no' not in rows_of(decomp.diagnostics())


def test_disagreement_is_the_hint_for_rank_2_against_the_verdict_not_c2():
    heads = {'ranks_hint': [Headline("ranks hint [2, 2]", None, True)],
             'second_direction_report': [Headline("not_c2 (SNR2 9.1)", 0, False), Headline("c2 (SNR2 8.0)", 1, True)]}
    found = _find_disagreements(heads, 2)
    assert len(found) == 1 and found[0].startswith("component 0") and "ranks_hint" in found[0] and "not_c2" in found[0]
    assert _find_disagreements({'a': [Headline("x", 0, None)], 'b': [Headline("y", 0, True)]}, 1) == []


def test_a_report_that_raises_never_makes_the_menu_fail(decomp):
    def boom(d):
        raise RuntimeError("boom")
    register(Diagnostic('raises_in_run', 'decomposition', "x", calls=lambda d: ["decomp.raises_in_run()"], run=boom))
    register(Diagnostic('raises_in_applies', 'decomposition', "x", calls=lambda d: [], applies=boom))
    try:
        menu = decomp.diagnostics(run=True)
        rows = rows_of(menu)
        assert rows['raises_in_run']['status'].startswith("failed: RuntimeError") and 'raises_in_run' not in menu.headlines
        assert "could not be checked" in rows['raises_in_applies']['reason']
        assert "second_direction_report" in menu.headlines
    finally:
        unregister('raises_in_run', 'decomposition')
        unregister('raises_in_applies', 'decomposition')


def test_the_menu_of_the_data_runs_its_reports(sample3):
    menu = sample3.diagnostics(run=True)
    assert set(menu.headlines) == {'ranks_hint', 'explain_component_count', 'peak_truncation', 'error_scale'}
    assert rows_of(menu)['peak_truncation']['calls'] == ["ssd.xr.peak_truncation()"]
    assert menu.disagreements == []
    assert "low-q ratio" in menu.headlines['ranks_hint'][0].text


def test_the_menu_needs_a_decomposition_or_data():
    from molass.Diagnostics import diagnostics
    with pytest.raises(TypeError):
        diagnostics(object())
