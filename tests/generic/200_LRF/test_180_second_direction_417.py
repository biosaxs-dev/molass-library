"""The second-direction report (molass-library#417): an interparticle c^2 term, two overlapping species, a clean peak and a baseline ramp, on simulated frames (no local data).
Reference: molass-researcher experiments/67_second_direction/README.md."""
import numpy as np
import pytest

from molass.LowRank.SecondDirection import second_direction_report, SNR2_GATE
from molass.Testing import interparticle_frames, hard_sphere_B, sphere_form_factor

RG = 33.0
R = np.sqrt(5 / 3) * RG


def _curve(nf=160, centre=60.0, s=8.0, tau=14.0):
    from scipy.special import erfc
    j = np.arange(nf, dtype=float)
    c = np.exp(-(j - centre) / tau + s ** 2 / (2 * tau ** 2)) * erfc((s ** 2 - tau * (j - centre)) / (np.sqrt(2) * s * tau))
    return c / c.max()


QV = np.linspace(0.0075, 0.3, 300)
ERR = 0.002 * (1 + 0.5 * np.exp(-QV / 0.03))
C = _curve()
A = 0.33 * sphere_form_factor(QV, RG)


def _noise(shape, scale, seed):
    return scale * np.tile(ERR[:, None], (1, shape[1])) * np.random.default_rng(seed).standard_normal(shape)


def _interparticle(K=0.51, noise_scale=1.0, seed=0):
    fr = interparticle_frames(A, hard_sphere_B(QV, A, K, R), C, QV, ERR, noise_scale=noise_scale, seed=seed, K=K, R_eff=R)
    return fr.M, fr.E


def _species(shift=6, ratio=0.25, noise_scale=1.0, seed=0):
    j = np.arange(len(C), dtype=float)
    c2 = np.interp(j - shift, j, C)
    A2 = 0.33 * sphere_form_factor(QV, 22.0)
    M0 = A[:, None] * C[None, :] + ratio * A2[:, None] * c2[None, :]
    E = np.tile(ERR[:, None], (1, len(C)))
    return M0 + _noise(M0.shape, noise_scale, seed), E


def _clean(seed=0):
    M0 = A[:, None] * C[None, :]
    return M0 + _noise(M0.shape, 1.0, seed), np.tile(ERR[:, None], (1, len(C)))


def _ramp(M, amp):
    half = np.where(C >= 0.5)[0]
    s = np.zeros(len(C))
    s[half] = (np.arange(len(half)) - len(half) / 2) / (len(half) / 2)
    return M + amp * 0.33 * s[None, :]


@pytest.mark.fast
def test_an_interparticle_term_reads_as_a_pure_c2_term():
    r = second_direction_report(QV, *_interparticle())
    t = r['time_side']
    assert r['readable'] and r['snr2'] > SNR2_GATE and r['baseline']['flag'] == 'none'
    assert t['closure_rho_min'] < 0.06 and t['cef'] > 0.9 and abs(t['parity']) < 0.1 and t['hysteresis'] < 1.5


@pytest.mark.fast
def test_a_shifted_second_species_reads_as_another_time_profile():
    r = second_direction_report(QV, *_species())
    t = r['time_side']
    assert r['readable']
    assert t['closure_rho_min'] > 0.15 and t['cef'] < 0.3 and t['parity'] > 0.5 and t['hysteresis'] > 3


@pytest.mark.fast
def test_no_second_direction_is_not_read_and_a_wrong_noise_scale_divides_out():
    r = second_direction_report(QV, *_clean())
    assert not r['readable'] and r['time_side'] == {} and "nothing is read" in repr(r)
    # the stated error 2.5 times too small: the hysteresis is normalised by the noise scale and stays near 1 for a c^2 term
    r2 = second_direction_report(QV, *_interparticle(K=1.0, noise_scale=2.5))
    assert r2['readable'] and r2['time_side']['hysteresis'] < 1.5


@pytest.mark.fast
def test_a_baseline_ramp_is_flagged_and_the_report_says_the_time_side_is_then_unreliable():
    M, E = _interparticle()
    assert second_direction_report(QV, M, E)['baseline']['flag'] == 'none'
    r = second_direction_report(QV, _ramp(M, 0.03), E)
    assert r['baseline']['flag'] == 'likely' and r['baseline']['d3'] < 0.15 and r['baseline']['snr3'] > 2
    assert "baseline" in " ".join(r['notes']) and "correct the baseline first" in repr(r)
    M0 = A[:, None] * C[None, :]                              # a clean peak with a ramp is rank 2: the flat vector is in the top-2 subspace
    r0 = second_direction_report(QV, _ramp(M0, 0.03) + _noise(M0.shape, 1.0, 1), np.tile(ERR[:, None], (1, len(C))))
    assert r0['baseline']['flag'] == 'likely' and r0['baseline']['d2'] < 0.15


@pytest.mark.fast
def test_the_decomposition_method_and_the_argument_errors():
    import molass
    from molass.Testing import simulate_tiny
    molass.set_progress(False)
    d = simulate_tiny().trimmed_copy().corrected_copy().quick_decomposition(num_components=1, proportions=[1])
    r = d.second_direction_report()
    assert set(r) >= {'snr2', 'readable', 'baseline', 'time_side', 'reference', 'window', 'notes'} and "second direction report" in repr(r)
    assert "half-maximum" in repr(r) and "may disagree" in repr(r)
    assert "absence of a warning" in repr(r)
    with pytest.raises(ValueError, match="stated error"):
        second_direction_report(QV, *(_clean()[0], None))
    with pytest.raises(ValueError, match="too small"):
        second_direction_report(QV, _clean()[0][:, :10], np.tile(ERR[:, None], (1, 10)))
    d.xr.E = None
    with pytest.raises(ValueError, match="stated error"):
        d.second_direction_report()


@pytest.mark.fast
def test_the_q_window_is_a_parameter_and_a_non_default_window_is_named_molass_library_437():
    M, E = _interparticle()
    default = second_direction_report(QV, M, E)
    narrow = second_direction_report(QV, M, E, q_max=0.10, q_min=0.02)
    assert default['window']['q_range'][1] < 0.25 and not any("default" in n for n in default['notes'])
    assert narrow['window']['q_range'][0] >= 0.02 and narrow['window']['q_range'][1] < 0.10 and narrow['window']['n_rows'] < default['window']['n_rows']
    assert any("not the default q < 0.25" in n for n in narrow['notes'])
    assert narrow['verdict'] == 'c2' == default['verdict']


@pytest.mark.fast
def test_the_component_windows_feed_the_report_unchanged_molass_library_438():
    import molass
    from molass.Testing import simulate_tiny
    molass.set_progress(False)
    d = simulate_tiny().trimmed_copy().corrected_copy().quick_decomposition(num_components=1, proportions=[1])
    (start, stop), = d.get_component_windows()
    wide, = d.get_component_windows(level=0.1)
    assert 0 <= wide[0] <= start < stop <= wide[1] <= d.xr.M.shape[1]
    y = d.xr_ccurves[0].get_y(np.arange(d.xr.M.shape[1], dtype=float))
    assert y[start] >= 0.5 * y.max() > y[start - 1] and y[stop - 1] >= 0.5 * y.max() and (stop == len(y) or y[stop] < 0.5 * y.max())
    (f0, f1), = d.get_component_windows(as_frame_numbers=True)
    assert (f0, f1) == (int(d.xr.jv[start]), int(d.xr.jv[stop - 1]) + 1)
    assert d.second_direction_report(frames=(start, stop))['window']['frames'] == (start, stop)


@pytest.mark.fast
def test_the_plain_verdict_rule_and_its_order_molass_library_424():
    from molass.LowRank.SecondDirection import second_direction_verdict as v
    assert v(2.9, 'none', None, None) == 'none' and v(SNR2_GATE, 'none', 0.99, 0.01) == 'none'        # the gate: SNR2 must be above 3
    assert v(None, 'none', None, None) == 'none'
    assert v(50, 'likely', 0.99, 0.01) == 'baseline' and v(2.0, 'likely', None, None) == 'none'          # the gate comes first
    assert v(50, 'none', 0.98, 0.03) == 'c2' and v(50, 'possible', 0.93, 0.06) == 'c2'                # boundaries are inclusive; 'possible' keeps the verdict
    assert v(50, 'none', 0.92, 0.03) == 'unclear' and v(50, 'none', 0.98, 0.07) == 'unclear'
    assert v(50, 'none', 0.86, 0.054) == 'unclear'                                                    # a width-only species
    assert v(50, 'none', 0.79, 0.03) == 'not_c2' and v(50, 'none', 0.98, 0.11) == 'not_c2'
    assert v(50, 'none', 0.30, 0.20) == 'not_c2'


@pytest.mark.fast
def test_the_verdict_on_the_simulated_truths_and_in_the_text_molass_library_424():
    r = second_direction_report(QV, *_interparticle())
    assert r['verdict'] == r.verdict == 'c2' and r.headline in repr(r) and "Verdict:" in repr(r) and "monomer-dimer" in r.meaning
    assert second_direction_report(QV, *_species())['verdict'] == 'not_c2'
    r0 = second_direction_report(QV, *_clean())
    assert r0.verdict == 'none' and "No evidence either way" in r0.meaning and "Verdict: no second direction above the noise" in repr(r0)
    M, E = _interparticle()
    rb = second_direction_report(QV, _ramp(M, 0.03), E)
    assert rb.verdict == 'baseline' and "Correct the baseline first" in rb.meaning
    from molass.LowRank import SecondDirection as S
    assert set(S.VERDICT_HEADLINES) == set(S.VERDICT_MEANINGS) == {'none', 'baseline', 'c2', 'unclear', 'not_c2'}

@pytest.mark.fast
def test_the_hysteresis_of_a_c2_term_is_near_one_also_when_the_error_varies_along_the_frames_and_the_noise_scale_is_off_molass_library_425():
    # a stated error that varies along the frames (as the real ones do: larger where the intensity is larger) made the median-whitened noise
    # estimate 1.3 times too large and the hysteresis 0.77 instead of 1
    fr = interparticle_frames(A, hard_sphere_B(QV, A, 0.51, R), C, QV, ERR, noise_scale=0.0, seed=0, K=0.51, R_eff=R)
    E = np.tile(ERR[:, None], (1, len(C))) * (0.6 + 0.8 * C)[None, :]
    for scale in (1.0, 2.5):                                   # the stated error right, and 2.5 times too small
        values = []
        for seed in range(4):
            M = fr.M + scale * E * np.random.default_rng(10 + seed).standard_normal(E.shape)
            r = second_direction_report(QV, M, E)
            assert r['verdict'] == 'c2'
            values.append(r['time_side']['hysteresis'])
        assert 0.85 < np.mean(values) < 1.15, (scale, values)


@pytest.mark.fast
def test_composition_change_scores_match_the_research_definition_103():
    from molass.LowRank.SecondDirection import _composition_change_report
    clean = _composition_change_report(QV, *_interparticle(), 33.0)
    shifted = _composition_change_report(QV, *_species(), 33.0)
    assert clean['A']['value'] == pytest.approx(0.31147965920184845)
    assert clean['B']['value'] == pytest.approx(0.9083456351005891)
    assert clean['flag'] is False
    assert shifted['A']['value'] == pytest.approx(22.958982742537177)
    assert shifted['B']['value'] == pytest.approx(0.830001819029313)
    assert shifted['flag'] is True and shifted.flag is True
    assert len(shifted['A']['levels']) > 0
    assert "correct baseline" in repr(shifted) and "provisional" in repr(shifted)


@pytest.mark.fast
def test_composition_change_reports_unavailable_indicators_without_a_false_negative():
    from molass.LowRank.SecondDirection import _composition_change_report
    M, E = _clean()
    small = _composition_change_report(QV, M, E, 10.0)
    assert small['B']['value'] is None and "not applicable" in small['B']['reason']
    assert small['flag'] is False
    assert "q_star 0.29" in repr(small)
    unknown_rg = _composition_change_report(QV, M, E, np.nan)
    assert unknown_rg['B']['value'] is None and unknown_rg['flag'] is None
    high_only = QV >= 0.05
    missing_a = _composition_change_report(QV[high_only], M[high_only], E[high_only], 33.0)
    assert missing_a['A']['value'] is None and "no points" in missing_a['A']['reason']
    assert missing_a['flag'] is None
    short_q = QV < 0.15
    missing_b = _composition_change_report(QV[short_q], M[short_q], E[short_q], 16.0)
    assert missing_b['B']['value'] is None and "no q points" in missing_b['B']['reason']
    assert missing_b['flag'] is None
    E[0, 0] = 0
    with pytest.raises(ValueError, match="E must be positive"):
        _composition_change_report(QV, M, E, 33.0)


@pytest.mark.fast
def test_composition_change_can_be_flagged_by_b_alone():
    from molass.LowRank.SecondDirection import _composition_change_report
    M = A[:, None] * C[None, :] + 0.01 * (QV[:, None] >= 0.12) * C[None, :] ** 2
    E = np.tile(ERR[:, None], (1, len(C)))
    result = _composition_change_report(QV, M, E, 33.0)
    assert result['A']['flag'] is False
    assert result['B']['flag'] is True
    assert result['flag'] is True


@pytest.mark.fast
def test_composition_change_report_is_opt_in_and_preserves_decomposition_state():
    import molass
    from molass.Testing import simulate_tiny
    molass.set_progress(False)
    d = simulate_tiny().trimmed_copy().corrected_copy().quick_decomposition(num_components=1, proportions=[1])
    d.update_xr_ranks([2])
    original_ranks = d.xr_ranks
    original_guinier = d.guinier_objects
    report = d.composition_change_report()
    assert d.xr_ranks is original_ranks and d.guinier_objects is original_guinier
    assert report['flag'] in (True, False, None)
    with d.using_ranks([1]):
        assert report['rg1'] == pytest.approx(d.get_rgs()[0])
    d.num_components = 2
    with pytest.raises(ValueError, match="one-component"):
        d.composition_change_report()
    d.num_components = 1
    d.xr.E = None
    with pytest.raises(ValueError, match="stated error"):
        d.composition_change_report()