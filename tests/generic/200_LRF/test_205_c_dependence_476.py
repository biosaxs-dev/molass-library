"""rank2_report(): does the low-q change follow the concentration, and the Rg against c (molass-library#476)? Known-truth frames; no local data."""
import warnings

import numpy as np
import pytest

from molass.LowRank.CDependence import c_dependence, rg_against_c
from molass.LowRank.Rank2Report import _c_dependence_findings
from molass.Testing import interparticle_cases

Q = np.linspace(0.008, 0.3, 300)
WINDOW = (20, 180)


def _case(case='clean', strength=0.0):
    return interparticle_cases(Q, 0.0005, strengths=(strength,), case=case, n_frames=200, centres=(90,))


@pytest.mark.fast
@pytest.mark.parametrize("case, strength, verdict", [('clean', 0.255, 'c-function'), ('clean', 0.0, 'none'), ('drift', 0.0, 'loop'), ('aggregate', 0.0, 'loop')])
def test_the_verdict_separates_an_interparticle_effect_from_a_drift_or_a_second_species(case, strength, verdict):
    d = _case(case, strength)
    result = c_dependence(Q, d.M, d.E, WINDOW)
    assert result['verdict'] == verdict
    findings = _c_dependence_findings(result)
    assert [f.code for f in findings] == (['c_dependence_loop'] if verdict == 'loop' else [])


@pytest.mark.fast
def test_the_rg_of_the_flanks_extrapolates_toward_the_true_rg():
    d = _case(strength=0.255)
    result = rg_against_c(Q, d.M, d.E, WINDOW)
    rgs = [b['rg'] for b in result['bins']]
    assert rgs == sorted(rgs, reverse=True)                       # repulsion: the apparent Rg falls with c
    assert result['rg_dilute'] == pytest.approx(d.rgs[0], abs=1.0) and result['rg_dilute'] > rgs[0]


@pytest.mark.fast
def test_no_test_without_the_lowest_q_or_the_stated_error():
    d = _case(strength=0.255)
    assert c_dependence(Q, d.M, None, WINDOW) is None
    cut = Q >= 0.045                                              # q Rg of the first kept row is above the anchor
    assert c_dependence(Q[cut], d.M[cut], d.E[cut], WINDOW) is None


def test_rank2_report_carries_the_c_dependence_and_get_xr_matrices_warns_about_an_added_bend():
    import molass_data
    from molass.DataObjects import SecSaxsData as SSD
    decomp = SSD(molass_data.SAMPLE1).trimmed_copy().corrected_copy().quick_decomposition(num_components=3)
    decomp.update_xr_ranks([2, 2, 2])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        decomp.get_xr_matrices()
    report = decomp.rank2_report()
    bent = [k for k, entry in report.items() if 'rank2_adds_bend' in [f.code for f in entry['findings']]]
    messages = [str(w.message) for w in caught if "increases the departure" in str(w.message)]
    assert bent and len(messages) == len(bent)
    assert all(entry['c_dependence']['verdict'] == 'none' for entry in report.values())
    assert all(entry['rg_against_c']['rg_dilute'] is None for entry in report.values())    # nothing to extrapolate
    assert "lowest q against the concentration" in repr(report)
