"""
A rank-2 component whose second direction is not a c^2 term says so (molass-library#487): the finding ``second_direction_not_c2`` of ``rank2_report()``
and one ``UserWarning`` of ``get_xr_matrices()``, with the Rg beside the rank-1 Rg (``get_rg_info()['rg_rank1']``).

SAMPLE4 as one component reads ``not_c2`` (SNR2 4.7); SAMPLE3 reads ``c2`` (the interparticle effect of the real data).
"""
import warnings
import pytest
from molass import get_version
get_version(toml_only=True)


def _prepared(name):
    import molass_data
    from molass.DataObjects import SecSaxsData as SSD
    return SSD(getattr(molass_data, name)).trimmed_copy().corrected_copy()


def second_direction_warnings(caught):
    return [str(w.message) for w in caught if "second direction" in str(w.message)]


@pytest.fixture(scope="module")
def sample4():
    return _prepared("SAMPLE4")


@pytest.fixture(scope="module")
def sample3():
    return _prepared("SAMPLE3")


def test_a_not_c2_verdict_gives_the_finding_and_one_warning(sample4):
    decomp = sample4.quick_decomposition(1)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        decomp.update_xr_ranks([2])
        decomp.get_xr_matrices()
        decomp.get_xr_matrices()                                       # the same ranks: not warned again
    messages = second_direction_warnings(caught)
    assert len(messages) == 1 and "not_c2" in messages[0] and "against" in messages[0] and "rank2_report" in messages[0]
    finding = next(f for f in decomp.rank2_report()[0]['findings'] if f.code == 'second_direction_not_c2')
    assert finding.values['verdict'] == 'not_c2' and finding.values['snr2'] > 0
    start, stop = finding.values['window']
    assert f"frames {start}-{stop - 1}" in messages[0] and "half-maximum" in messages[0]
    assert finding.values['rg_corrected'] == pytest.approx(decomp.get_rgs()[0])
    assert finding.values['rg_rank1'] != pytest.approx(finding.values['rg_corrected'])
    assert str(decomp.rank2_report()).count("second_direction_not_c2") == 1


def test_the_rank_1_rg_is_beside_the_rank_2_rg(sample4):
    decomp = sample4.quick_decomposition(1)
    rank1 = decomp.get_rg_info()[0]
    assert rank1['rank'] == 1 and rank1['rg_rank1'] == rank1['Rg']
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with decomp.using_ranks([2]):
            rank2 = decomp.get_rg_info()[0]
    assert rank2['rank'] == 2 and rank2['rg_rank1'] == pytest.approx(rank1['Rg'])
    assert abs(rank2['Rg'] - rank2['rg_rank1']) > 0.5


def test_a_c2_verdict_gives_no_finding_and_no_warning(sample3):
    decomp = sample3.quick_decomposition(1)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        decomp.update_xr_ranks([2])
        decomp.get_xr_matrices()
    assert second_direction_warnings(caught) == []
    assert 'second_direction_not_c2' not in [f.code for f in decomp.rank2_report()[0]['findings']]


def test_a_comparison_asked_for_on_purpose_does_not_warn(sample4):
    decomp = sample4.quick_decomposition(1)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        decomp.get_xr_matrices(ranks=[2])
        decomp.recommend_ranks()
    assert second_direction_warnings(caught) == []
    assert decomp.xr_ranks is None


def test_the_rank_2_legend_and_the_analysis_diagnostics_name_the_rg_inflation_caveat(sample4):
    import matplotlib.pyplot as plt
    from molass.PlotUtils.DecompositionPlot import make_guinier_plot, rank1_rgs_for_legend
    from molass.Rigorous.AnalysisFolder import _rg_inflation_findings
    decomp = sample4.quick_decomposition(1)
    assert rank1_rgs_for_legend(decomp) == {} and _rg_inflation_findings(decomp) == []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with decomp.using_ranks([2]):
            fig, ax = plt.subplots()
            make_guinier_plot(ax, decomp.xr.qv, decomp.get_xr_components(), rg_rank1=rank1_rgs_for_legend(decomp))
            legend = " ".join(t.get_text() for t in ax.get_legend().get_texts())
            findings = _rg_inflation_findings(decomp)
    plt.close(fig)
    assert "rank 1:" in legend
    assert len(findings) == 1 and findings[0].startswith("component 0: Rg inflation caveat")


def test_the_advisory_report_never_fails_the_operation(sample4, monkeypatch):
    from molass.LowRank.Decomposition import Decomposition

    def boom(self, *args, **kwargs):
        raise RuntimeError("boom")
    decomp = sample4.quick_decomposition(1)
    monkeypatch.setattr(Decomposition, "second_direction_report", boom)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        decomp.update_xr_ranks([2])
        matrices = decomp.get_xr_matrices()
    assert second_direction_warnings(caught) == [] and matrices.P.shape[1] == 1
    assert 'second_direction_not_c2' not in [f.code for f in decomp.rank2_report()[0]['findings']]
