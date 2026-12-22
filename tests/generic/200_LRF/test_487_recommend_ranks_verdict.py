"""
recommend_ranks() with the second-direction verdict and the low-q ratio (molass-library#487; known-truth cells of molass-researcher experiment 95, a few seeds each).

* no c^2 term (a plain species, a composition change): never ``'recommended'`` and never the verdict ``'c2'``; a ``not_c2`` verdict keeps the component out of ``ranks_with_possible``;
* an interparticle effect of the strength of SAMPLE3 (K = 0.255, hard-sphere range): the verdict ``'c2'``;
* a long-range effect (R_eff 122 A, K = 0.3): the low-q ratio is below the threshold of the ranks hint and the level is not ``'rank 1'``.
"""
import warnings

import numpy as np
import pytest
from molass import get_version
get_version(toml_only=True)
from molass.LowRank.RecommendRanks import RankRecommendation, SENTENCES
from molass.Testing.Interparticle import interparticle_frames, hard_sphere_B, sphere_form_factor
from molass.Testing.InterparticleCases import interparticle_cases, _emg

QV = np.linspace(0.0095, 0.3, 300)
ERR = 0.002 * (1 + 0.5 * np.exp(-QV / 0.03))


def _decomposition(case):
    import molass
    molass.set_progress(False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return case.to_ssd(trimmed=True).corrected_copy().quick_decomposition(num_components=1)


def _recommend(decomp):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return decomp.recommend_ranks()


def _entry(level, verdict=None):
    return {"level": level, "sentence": SENTENCES[level], "K": None, "D": None, "D_over_2R": None, "delta_chi2": None, "F2": None, "dRg": None, "verdict": verdict}


def test_a_not_c2_verdict_keeps_a_possible_component_out_of_the_ranks_with_possible():
    rec = RankRecommendation()
    for k, (level, verdict) in enumerate([("recommended", "c2"), ("possible", "not_c2"), ("possible", "none"), ("possible", None), ("rank 1", "not_c2")]):
        rec[k] = _entry(level, verdict)
    assert rec.ranks == [2, 1, 1, 1, 1]
    assert rec.ranks_with_possible == [2, 1, 2, 2, 1]
    assert "second direction: not_c2" in repr(rec)


@pytest.mark.parametrize("seed", [0, 1])
def test_an_interparticle_effect_of_the_strength_of_sample3_reads_c2(seed):
    case = interparticle_cases(QV, ERR, rg=33.0, strengths=(0.255,), centres=[150], amplitudes=0.33, seed=seed)
    rec = _recommend(_decomposition(case))
    assert rec[0]['verdict'] == 'c2' and rec[0]['level'] in ('recommended', 'possible')
    assert rec.ranks_with_possible == [2]


@pytest.mark.parametrize("seed", [0, 1])
def test_a_plain_species_is_never_c2_or_recommended(seed):
    case = interparticle_cases(QV, ERR, rg=24.5, strengths=(0.0,), centres=[150], amplitudes=0.33, seed=seed)
    rec = _recommend(_decomposition(case))
    assert rec[0]['verdict'] != 'c2' and rec[0]['level'] == 'rank 1' and rec.ranks_with_possible == [1]


@pytest.mark.parametrize("seed", [0, 1])
def test_a_composition_change_reads_not_c2_and_is_kept_at_rank_1_and_the_finding_names_it(seed):
    case = interparticle_cases(QV, ERR, rg=[28.5, 24.5], strengths=(0.0, 0.0), centres=[138, 160], amplitudes=[0.1, 0.33], seed=seed)
    decomp = _decomposition(case)
    rec = _recommend(decomp)
    assert rec[0]['verdict'] == 'not_c2' and rec[0]['level'] != 'recommended'
    assert rec.ranks == [1] and rec.ranks_with_possible == [1]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        decomp.update_xr_ranks([2])
        codes = [f.code for f in decomp.rank2_report()[0]['findings']]
    assert 'second_direction_not_c2' in codes


def _long_range(strength, seed):
    c = _emg(np.arange(300.0), 150.0)
    A = 0.33 * sphere_form_factor(QV, 33.0)
    B = hard_sphere_B(QV, A, strength, 122.0) if strength else np.zeros_like(A)
    return interparticle_frames(A, B, c, QV, ERR, seed=seed, K=strength or None, R_eff=122.0)


@pytest.mark.parametrize("seed", [0, 1])
def test_a_long_range_effect_is_not_left_at_rank_1(seed):
    rec = _recommend(_decomposition(_long_range(0.3, seed)))
    assert rec.info['low_q_ratio'] < rec.info['low_q_threshold']
    assert rec[0]['level'] in ('recommended', 'possible') and rec.ranks_with_possible == [2]


def test_without_an_effect_the_low_q_ratio_does_not_raise_the_level():
    rec = _recommend(_decomposition(_long_range(0.0, 0)))
    assert rec.info['low_q_ratio'] > rec.info['low_q_threshold'] and rec[0]['level'] == 'rank 1' and rec[0]['route'] is None


def test_the_matched_filter_is_capped_by_a_not_c2_verdict(monkeypatch):
    import molass.LowRank.RecommendRanks as rr
    case = interparticle_cases(QV, ERR, rg=33.0, strengths=(0.255,), centres=[150], amplitudes=0.33, seed=0)
    decomp = _decomposition(case)
    monkeypatch.setattr(rr, "_second_direction_verdict", lambda d, w: ('not_c2', 7.0))
    rec = _recommend(decomp)
    assert rec[0]['level'] == 'possible' and rec[0]['sentence'] == SENTENCES['capped']
    assert rec.ranks == [1] and rec.ranks_with_possible == [1]
