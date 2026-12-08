"""compute_propagated_error on a low-rank matrix with a numerical direction left in it (molass-library#440): the propagated error must not explode."""
import numpy as np
import pytest

from molass.LowRank.ErrorPropagate import compute_propagated_error


def _case(seed=0, tiny=7e-15):
    rng = np.random.default_rng(seed)
    nq, nf = 200, 300
    U, _ = np.linalg.qr(rng.standard_normal((nq, 5)))
    V, _ = np.linalg.qr(rng.standard_normal((nf, 5)))
    s = np.array([1.0, 0.3, 0.1, 0.03, tiny])             # nominal rank 4 and one direction of relative size 1e-14
    M = (U * s) @ V.T
    E = np.full(M.shape, 1e-3)
    # a corrected profile: inside the nominal subspace plus a part outside it (in the numerical direction)
    P = U[:, :4] @ rng.standard_normal((4, 2)) + 1e-3 * (U[:, 4:5] @ rng.standard_normal((1, 2)))
    return M, E, P


@pytest.mark.fast
@pytest.mark.parametrize("seed", [0, 1, 2])
def test_a_numerical_direction_does_not_explode_the_propagated_error(seed):
    M, E, P = _case(seed)
    Pe = compute_propagated_error(M, P, E)
    assert np.isfinite(Pe).all() and np.median(Pe / np.abs(P)) < 10
    old = np.linalg.pinv(M, rcond=1e-15) @ P                  # the earlier cut-off keeps the direction: the error is 1e8 times the profile
    assert np.median(np.sqrt(E ** 2 @ old ** 2) / np.abs(P)) > 1e6


@pytest.mark.fast
def test_a_well_conditioned_matrix_is_unchanged():
    rng = np.random.default_rng(3)
    M = rng.standard_normal((50, 40))
    P = rng.standard_normal((50, 2))
    E = np.full(M.shape, 0.01)
    expected = np.sqrt(E ** 2 @ (np.linalg.pinv(M) @ P) ** 2)
    assert np.allclose(compute_propagated_error(M, P, E), expected)


# ---- what Pe is and how far it can be trusted (molass-library#440, items 2 and 3) ----------------------------------------------------------

def _curves(cond_target=None, n=300):
    j = np.arange(n, dtype=float)
    c = np.exp(-0.5 * ((j - 120) / 15.0) ** 2)
    return np.array([c, c ** 2]) if cond_target is None else np.array([c, c + (c ** 2 - c) / cond_target])


@pytest.mark.fast
def test_pe_is_exactly_the_linear_propagation_for_the_plain_fit_of_a_given_curve_matrix():
    rng = np.random.default_rng(5)
    C = _curves()
    P0 = rng.standard_normal((120, 2))
    M = P0 @ C                                                    # noise-free low-rank matrix
    E = 0.01 + 0.01 * rng.random(M.shape)
    P = M @ np.linalg.pinv(C)                                     # the plain fit P = M pinv(C)
    expected = np.sqrt(E ** 2 @ np.linalg.pinv(C) ** 2)           # Var P_qi = sum_j E_qj^2 pinv(C)_ji^2
    np.testing.assert_allclose(compute_propagated_error(M, P, E), expected, rtol=1e-6)


@pytest.mark.fast
def test_pe_matches_the_scatter_over_noise_draws_in_the_linear_case():
    rng = np.random.default_rng(6)
    C = _curves()
    M = rng.standard_normal((60, 2)) @ C
    E = np.full(M.shape, 0.02)
    pinv = np.linalg.pinv(C)
    P_draws = np.array([(M + E * rng.standard_normal(M.shape)) @ pinv for _ in range(1500)])
    Pe = compute_propagated_error(M, M @ pinv, E)
    ratio = P_draws.std(axis=0, ddof=1) / Pe
    assert 0.93 < np.median(ratio) < 1.07 and ratio.min() > 0.85 and ratio.max() < 1.15


@pytest.mark.fast
@pytest.mark.parametrize("cond", [3.0, 30.0, 300.0, 3000.0])
def test_pe_grows_with_the_conditioning_of_the_curves_and_stays_finite(cond):
    rng = np.random.default_rng(7)
    C = _curves(cond)
    M = rng.standard_normal((50, 2)) @ C
    E = np.full(M.shape, 0.01)
    P = M @ np.linalg.pinv(C, rcond=1e-14)
    Pe = compute_propagated_error(M, P, E)
    assert np.isfinite(Pe).all() and Pe.max() < 1e6
    base = compute_propagated_error(M, M @ np.linalg.pinv(_curves(3.0)), E)
    assert np.median(Pe) >= np.median(base) * 0.99                 # collinear curves amplify the noise


@pytest.mark.fast
def test_a_numerically_singular_curve_matrix_stays_finite():
    c = _curves()[0]
    C = np.array([c, c * (1 + 1e-15)])                              # identical curves: rank 1
    M = np.outer(np.arange(1, 41, dtype=float), c)
    P = M @ np.linalg.pinv(C)
    Pe = compute_propagated_error(M, P, np.full(M.shape, 0.01))
    assert np.isfinite(Pe).all() and np.median(Pe / np.abs(P).clip(1e-12)) < 1e3


@pytest.mark.fast
def test_the_uncertainty_summary_and_its_finding():
    from molass.LowRank.Rank2Report import uncertainty_summary, uncertainty_findings, UNCERTAINTY_NOT_INFORMATIVE
    qv = np.linspace(0.01, 0.3, 100)
    P = np.exp(-(qv * 30.0) ** 2 / 3.0)
    M = np.outer(P, _curves()[0, :80]) + np.outer(np.cos(40 * qv), _curves()[1, :80])
    c = _curves()[0]
    ok = uncertainty_summary(qv, P, 0.003 * P, 30.0, c, M, 2)
    assert ok['statistical_only'] and abs(ok['rel_guinier'] - 0.003) < 1e-9 and ok['finite'] and ok['cond_c_c2'] > 1 and 0 <= ok['outside_fraction'] <= 1
    assert uncertainty_findings(ok) == []
    big = uncertainty_summary(qv, P, 2.0 * np.abs(P), 30.0, c, M, 2)                 # the error is twice the profile
    f = uncertainty_findings(big)
    assert [x.code for x in f] == ['uncertainty_not_informative'] and f[0].values['threshold'] == UNCERTAINTY_NOT_INFORMATIVE and "twice" not in f[0].plain
    bad = uncertainty_summary(qv, P, np.where(qv > 0.2, np.nan, 0.003 * P), 30.0, c, M, 2)
    assert bad['finite'] is False and [x.code for x in uncertainty_findings(bad)] == ['uncertainty_not_informative']
    assert np.isnan(uncertainty_summary(qv, P, None, 30.0, c, M, 2)['rel_guinier']) and uncertainty_findings(uncertainty_summary(qv, P, None, 30.0, c, M, 2)) == []
    assert np.isnan(uncertainty_summary(qv, P, 0.003 * P, None, c, M, 2)['rel_guinier'])      # no Rg: no Guinier region to read


@pytest.mark.fast
def test_the_rank2_report_states_that_the_uncertainty_is_statistical_only():
    import molass
    from molass.Testing import simulate_tiny
    molass.set_progress(False)
    d = simulate_tiny().trimmed_copy().corrected_copy().quick_decomposition(num_components=1, proportions=[1])
    d.update_xr_ranks([2])
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rep = d.rank2_report()
    unc = rep[0]['uncertainty']
    assert unc['statistical_only'] and np.isfinite(unc['rel_guinier']) and unc['rel_guinier'] < 1 and unc['cond_c_c2'] > 1
    assert "uncertainty (Pe of get_xr_matrices): statistical only, given the curve and K" in repr(rep)
    assert not any(f.code == 'uncertainty_not_informative' for f in rep[0]['findings'])


# ---- validation against the pipeline (slow) -------------------------------------------------------------------------------------------------

def _pipeline_run(seed, K=0.255):
    import molass
    from molass.Testing.Interparticle import interparticle_frames, sphere_form_factor, hard_sphere_B
    molass.set_progress(False)
    qv = np.linspace(0.0143, 0.4268, 200)
    j = np.arange(120, dtype=float)
    c = np.exp(-0.5 * ((j - 50) / 9.0) ** 2) * (1 + 0.5 * np.tanh((j - 50) / 12.0))
    A = 0.33 * sphere_form_factor(qv, 33.0)
    B = hard_sphere_B(qv, A, K=K, R_eff=np.sqrt(5 / 3) * 33.0)
    fr = interparticle_frames(A, B, c / c.max(), qv, 0.0006 * (1 + 0.3 * np.exp(-qv / 0.05)), noise_scale=1.0, seed=seed)
    d = fr.to_ssd().trimmed_copy(small_angle_limit="none").corrected_copy().quick_decomposition(1)
    out = {}
    for rank in (1, 2):
        d.update_xr_ranks([rank])
        m = d.get_xr_matrices()
        out[rank] = (m.P[:, 0].copy(), m.Pe[:, 0].copy())
    return d.xr.qv, out


def test_pe_against_the_scatter_over_noise_draws_in_the_pipeline():
    """Hard-sphere K = 0.255 at the stated noise, 8 seeds, the whole q range: scatter of the profile over the draws divided by the reported Pe (medians per region).

    Measured with 12 seeds (K = 0.255 and 0.51): rank 1 1.0-1.6; rank 2 1.4 at low q, 0.25-0.45 at mid and high q. The bounds are those values with room for 8 seeds:
    Pe must not underestimate the scatter by more than a factor 2.5 anywhere, and must not be pessimistic at rank 1."""
    runs = [_pipeline_run(s) for s in range(8)]
    q = runs[0][0]
    nw = (q >= 0.04) & (q < 0.07)
    regions = {"low": (q >= 0.018) & (q < 0.04), "mid": (q >= 0.05) & (q < 0.12), "high": q > 0.2}
    ratios = {}
    for rank in (1, 2):
        scale = [r[1][rank][0][nw].mean() for r in runs]
        P = np.array([r[1][rank][0] / s for r, s in zip(runs, scale)])
        Pe = np.array([r[1][rank][1] / s for r, s in zip(runs, scale)]).mean(axis=0)
        sd = P.std(axis=0, ddof=1)
        ratios[rank] = {name: float(np.median(sd[m] / Pe[m])) for name, m in regions.items()}
    for rank in (1, 2):
        assert all(0.5 < v < 2.5 for k, v in ratios[rank].items() if rank == 1 or k == "low"), ratios
    assert ratios[2]["mid"] < 1.0 and ratios[2]["high"] < 1.0, ratios                      # at rank 2 Pe is conservative at mid and high q
