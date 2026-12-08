"""molass.Testing.interparticle_cases (molass-library#443): several components with a chosen c^2 strength and the baseline / drift / aggregate / overlap controls. No local data."""
import numpy as np
import pytest

from molass.Testing import interparticle_cases, InterparticleCase
from molass.LowRank.RecommendRanks import matched_filter, rule_m

QV = np.linspace(0.0075, 0.3, 300)
ERR = 0.002 * (1 + 0.5 * np.exp(-QV / 0.03))


def _case(**kw):
    kw.setdefault('rg', [33.0, 22.0])
    kw.setdefault('strengths', [0.255, 0.0])
    return interparticle_cases(QV, ERR, noise_scale=0.0, **kw)


@pytest.mark.fast
def test_the_clean_case_is_the_sum_of_the_a_and_b_terms_with_the_truth_attached():
    case = _case()
    assert isinstance(case, InterparticleCase) and case.interacting == [True, False] and case.case == 'clean' and case.amount == 0.0
    assert case.M.shape == case.E.shape == (len(QV), 300) and case.curves.shape == (2, 300) and case.A.shape == case.B.shape == (len(QV), 2)
    assert np.allclose(case.curves.max(axis=1), 1.0) and np.all(case.B[:, 1] == 0) and np.any(case.B[:, 0] < 0)
    assert np.allclose(case.M, case.A @ case.curves + case.B @ case.curves ** 2)


@pytest.mark.fast
def test_each_control_adds_only_its_own_artefact():
    clean = _case()
    base = _case(case='baseline', amount=0.06).M - clean.M
    assert np.allclose(base, 0.06 * 0.33)                                         # a constant offset of the given fraction of the amplitude
    agg = _case(case='aggregate').M - clean.M
    assert np.all(agg >= 0) and np.allclose(agg[:, :20], 0) and agg[:, -1].max() > 0     # grows in time, none before the first peak
    dimer = _case(case='overlap').M - clean.M
    assert np.linalg.matrix_rank(dimer, tol=1e-9) == 1 and np.all(dimer >= -1e-12) and int(np.argmax(dimer.sum(axis=0))) < clean.centres[0]
    drift = _case(case='drift')
    assert not np.allclose(drift.M, clean.M) and np.allclose(drift.A, clean.A) and np.allclose(drift.B, clean.B)    # the truth A, B is the undrifted one


@pytest.mark.fast
def test_the_noise_is_the_stated_error_times_the_scale_and_is_reproducible():
    noisy = lambda s, seed=0: interparticle_cases(QV, ERR, noise_scale=s, seed=seed, rg=33.0).M
    clean = interparticle_cases(QV, ERR, noise_scale=0.0, rg=33.0).M
    assert np.allclose(noisy(1.0), noisy(1.0)) and not np.allclose(noisy(1.0, 0), noisy(1.0, 1))
    resid = (noisy(4.0) - clean) / ERR[:, None]
    assert abs(resid.std() - 4.0) < 0.2


@pytest.mark.fast
def test_arguments_are_checked():
    with pytest.raises(ValueError, match="unknown case"):
        interparticle_cases(QV, ERR, case='ramp')
    with pytest.raises(ValueError, match="one per component"):
        interparticle_cases(QV, ERR, rg=[33.0, 22.0, 10.0], strengths=[0.1, 0.0])
    with pytest.raises(ValueError, match="one value per component"):
        interparticle_cases(QV, ERR, strengths=[0.1, 0.0], centres=[100.0])


@pytest.mark.fast
@pytest.mark.parametrize("seed", [0, 1, 2])
def test_the_matched_filter_reads_the_effect_but_not_the_baseline_control(seed):
    effect = interparticle_cases(QV, ERR, rg=33.0, strengths=[0.255], seed=seed)
    assert rule_m(matched_filter(QV, effect.M, effect.E, effect.curves, 0))
    control = interparticle_cases(QV, ERR, rg=33.0, strengths=[0.0], case='baseline', amount=0.06, seed=seed)
    assert not rule_m(matched_filter(QV, control.M, control.E, control.curves, 0))

@pytest.mark.fast
@pytest.mark.parametrize("case, amount", [("clean", None), ("baseline", 0.06)])
def test_a_case_goes_through_the_pipeline_and_the_first_profile_is_recovered(case, amount):
    """molass-library#449: ``to_ssd`` of a two-component case; all five cases were also tried by hand (the first profile within 0.03 of the truth)."""
    import warnings
    import molass
    molass.set_progress(False)
    qv = np.linspace(0.0143, 0.4268, 200)
    err = 0.0006 * (1 + 0.3 * np.exp(-qv / 0.05))
    c = interparticle_cases(qv, err, rg=[33.0, 22.0], strengths=[0.255, 0.0], case=case, amount=amount, seed=1, n_frames=240, centres=[70, 150])
    ssd = c.to_ssd()
    assert ssd.simulation_truth.case is c and ssd.xr.M.shape == c.M.shape and ssd.uv is not None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d = ssd.trimmed_copy().corrected_copy().quick_decomposition(2)
    assert d.num_components == 2
    qd = d.xr.qv
    a_true = np.interp(qd, c.qv, c.A[:, 0])
    A_lib = d.get_xr_matrices()[2]
    low = (qd >= 0.018) & (qd < 0.04)
    deviation = [np.mean(np.abs(A_lib[low, k] / A_lib[low, k].mean() - a_true[low] / a_true[low].mean())) for k in range(2)]
    assert deviation[0] < 0.1                                                                # the first component of the decomposition is the first one of the case
