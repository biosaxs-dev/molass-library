"""Per-component rank recommendation (molass-library#434), rule M on simulated frames (no local data).
Reference: molass-researcher experiments/70_guinier_extensibility/README.md (71v-71x)."""
import numpy as np
import pytest
from scipy.special import erfc

from molass.LowRank.RecommendRanks import matched_filter, rule_m, RankRecommendation, SENTENCES
from molass.Testing import sphere_form_factor

QV = np.linspace(0.0075, 0.3, 300)
ERR = 0.002 * (1 + 0.5 * np.exp(-QV / 0.03))
J = np.arange(200, dtype=float)


def _curve(centre, s=8.0, tau=14.0):
    c = np.exp(-(J - centre) / tau + s ** 2 / (2 * tau ** 2)) * erfc((s ** 2 - tau * (J - centre)) / (np.sqrt(2) * s * tau))
    return c / c.max()


def _frames(rgs, amps, strengths, centres, noise=1.0, seed=0, baseline=0.0):
    curves = np.array([_curve(c) for c in centres])
    M = np.zeros((len(QV), len(J)))
    for rg, amp, K, c in zip(rgs, amps, strengths, curves):
        M += amp * sphere_form_factor(QV, rg)[:, None] * (c[None, :] - K * _hard_core(rg)[:, None] * c[None, :] ** 2)
    M += baseline * amps[0] * np.ones_like(M)
    E = np.tile(ERR[:, None], (1, len(J)))
    return M + noise * E * np.random.default_rng(seed).standard_normal(M.shape), E, curves


def _hard_core(rg):
    x = QV * 2 * np.sqrt(5 / 3) * rg
    return 3 * (np.sin(x) - x * np.cos(x)) / x ** 3


def test_an_interparticle_depression_is_recommended_with_a_physical_diameter():
    M, E, curves = _frames([33.0], [0.33], [0.255], [60.0])
    stat = matched_filter(QV, M, E, curves, 0)
    assert rule_m(stat)
    assert 0.8 < stat["D_over_2R"] < 1.2


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_no_interparticle_effect_is_not_recommended(seed):
    M, E, curves = _frames([33.0], [0.33], [0.0], [60.0], seed=seed)
    assert not rule_m(matched_filter(QV, M, E, curves, 0))


def test_a_baseline_offset_is_absorbed_by_the_constant_column():
    M, E, curves = _frames([33.0], [0.33], [0.0], [60.0], baseline=0.06)
    assert not rule_m(matched_filter(QV, M, E, curves, 0))
    assert matched_filter(QV, M, E, curves, 0, constant=False)["delta_chi2"] > 10 * matched_filter(QV, M, E, curves, 0)["delta_chi2"]


@pytest.mark.parametrize("strengths", [(0.255, 0.0), (0.0, 0.255), (0.255, 0.255), (0.0, 0.0)])
def test_two_components_are_told_apart_by_the_joint_least_squares(strengths):
    M, E, curves = _frames([33.0, 22.0], [0.33, 0.24], strengths, [60.0, 110.0])
    assert [rule_m(matched_filter(QV, M, E, curves, k)) for k in range(2)] == [s > 0 for s in strengths]


def test_the_recommendation_maps_levels_to_ranks():
    rec = RankRecommendation()
    for k, level in enumerate(["recommended", "possible", "rank 1", "undetermined"]):
        rec[k] = {"level": level, "sentence": SENTENCES[level], "K": None, "D": None, "D_over_2R": None, "delta_chi2": None, "F2": None, "dRg": None}
    assert rec.ranks == [2, 1, 1, 1]
    assert rec.ranks_with_possible == [2, 2, 1, 1]
    assert "component 2: possible" in repr(rec)


@pytest.mark.fast
def test_recommend_ranks_runs_on_a_quick_decomposition_with_r1():
    import molass
    from molass.Testing import simulate_tiny

    molass.set_progress(False)
    decomp = simulate_tiny().trimmed_copy().corrected_copy().quick_decomposition(num_components=1, proportions=[1])
    decomp.update_xr_ranks([1])
    original_ranks = list(decomp.xr_ranks)

    recommendation = decomp.recommend_ranks(with_r1=True)

    assert isinstance(recommendation, RankRecommendation)
    assert len(recommendation) == decomp.num_components
    assert recommendation.ranks in ([1], [2])
    assert decomp.xr_ranks == original_ranks


@pytest.mark.fast
def test_ranks_can_be_computed_without_changing_the_decomposition_441():
    import warnings
    import molass
    from molass.Testing import simulate_tiny
    import molass.LowRank.SoftBoundedLrf as sb

    molass.set_progress(False)
    decomp = simulate_tiny().trimmed_copy().corrected_copy().quick_decomposition(num_components=1, proportions=[1])
    assert decomp.xr_ranks is None                                   # the default stays None, not [1]
    guinier = decomp.get_guinier_objects()
    calls = []
    original = sb.apply_soft_bounded_lrf
    sb.apply_soft_bounded_lrf = lambda *a, **k: calls.append(1) or original(*a, **k)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            M, C, P2, Pe = decomp.get_xr_matrices(ranks=[2])
            P2_again = decomp.get_xr_matrices(ranks=[2])[2]
            with decomp.using_ranks([2]):
                assert decomp.xr_ranks == [2]
                P2_with = decomp.get_xr_matrices()[2]
            with pytest.raises(RuntimeError, match="boom"):
                with decomp.using_ranks([2]):
                    raise RuntimeError("boom")
    finally:
        sb.apply_soft_bounded_lrf = original
    assert decomp.xr_ranks is None and decomp.get_guinier_objects() is guinier
    assert decomp.soft_bounded_info is None and decomp.bounded_lrf_info is None
    assert np.allclose(P2, P2_again) and np.allclose(P2, P2_with)
    assert len(calls) == 2                                           # one for ranks=[2] (the second call is cached) and one inside using_ranks (its own cache)
    P2[:] = 0
    assert not np.allclose(decomp.get_xr_matrices(ranks=[2])[2], 0)  # the arrays are copies
    with pytest.raises(ValueError):
        decomp.get_xr_matrices(ranks=[2, 1])
    assert decomp.xr_ranks is None
