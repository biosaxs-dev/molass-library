"""rank2_report(): does the correction straighten the lower-q Guinier plot or add a bend (molass-library#435)? Synthetic profiles and a simulated decomposition; no local data."""
import warnings

import numpy as np
import pytest

from molass.LowRank.Rank2Report import lower_q_extensibility, extensibility_findings

Q = np.linspace(0.008, 0.3, 400)
RG = 30.0


def _profile(depression=0.0, upturn=0.0):
    p = np.exp(-(Q * RG) ** 2 / 3)
    return p * (1 - depression * np.exp(-(Q / 0.015) ** 2) + upturn * np.exp(-(Q / 0.015) ** 2))


def _codes(ext, cond=None):
    return [f.code for f in extensibility_findings(ext, cond)]


@pytest.mark.fast
def test_a_correction_that_adds_a_bend_is_named():
    ext = lower_q_extensibility(Q, _profile(depression=0.08), _profile())
    assert ext['status'] == 'adds_bend' and ext['d_corrected'] < ext['d_rank1'] - 0.005
    f, = extensibility_findings(ext)
    assert f.code == 'rank2_adds_bend' and "Ranks = 1" in f.check and f.values['d_corrected'] == ext['d_corrected']


@pytest.mark.fast
def test_a_correction_that_straightens_a_bend_is_information_not_a_finding():
    ext = lower_q_extensibility(Q, _profile(), _profile(depression=0.08))
    assert ext['status'] == 'improved' and ext['d_rank1'] < -0.005 and abs(ext['d_corrected']) < abs(ext['d_rank1'])
    assert _codes(ext) == []
    assert lower_q_extensibility(Q, _profile(), _profile())['status'] == 'straight'


@pytest.mark.fast
def test_an_upturn_at_rank_1_is_named_and_a_short_low_q_part_says_the_check_is_not_possible():
    assert _codes(lower_q_extensibility(Q, _profile(upturn=0.05), _profile(upturn=0.05))) == ['lowq_upturn']
    short = Q > 0.03
    assert lower_q_extensibility(Q[short], _profile()[short], _profile()[short]) is None
    assert _codes(None) == ['extensibility_unavailable']


@pytest.mark.fast
def test_nearly_collinear_elution_curves_are_named():
    ext = lower_q_extensibility(Q, _profile(), _profile())
    assert _codes(ext, cond=2.0) == [] and _codes(ext, cond=8.0) == ['components_degenerate']


@pytest.mark.fast
def test_rank2_report_carries_the_comparison_with_rank_1():
    import molass
    from molass.Testing import simulate_tiny
    molass.set_progress(False)
    d = simulate_tiny().trimmed_copy().corrected_copy().quick_decomposition(num_components=1, proportions=[1])
    d.update_xr_ranks([2])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rep = d.rank2_report()
    ext = rep[0]['extensibility']
    assert ext is None or ext['status'] in ('adds_bend', 'upturn', 'improved', 'straight', 'unchanged')
    assert "lower-q Guinier plot" in repr(rep)
