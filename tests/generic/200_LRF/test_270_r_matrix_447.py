"""molass-library#447: the R matrix of a decomposition (P_true = P_svd R), its polar factors, angles and non-negativity window; the conventions."""
import warnings

import numpy as np
import pytest

from molass.LowRank.RMatrix import compute_r_matrix, RMatrix


def _model(k=3, n_q=120, n_f=90, seed=0):
    rng = np.random.default_rng(seed)
    q = np.linspace(0.01, 0.3, n_q)
    P = np.array([np.exp(-(q * rg) ** 2 / 3) * (1 + 0.3 * (j + 1) * np.sin(8 * q * (j + 1))) for j, rg in enumerate([40, 28, 18][:k])]).T
    f = np.arange(n_f)
    C = np.array([np.exp(-0.5 * ((f - c) / 7.0) ** 2) * a for c, a in zip([25, 45, 65][:k], [1.0, 0.6, 0.8][:k])])
    return q, P, C, P @ C


@pytest.mark.fast
def test_for_an_exact_rank_k_model_p_is_u_r_and_det_r_is_the_volume_of_the_profiles():
    q, P, C, M = _model()
    r = compute_r_matrix(M, P, C)
    Ph = P / np.linalg.norm(P, axis=0)
    assert isinstance(r, RMatrix) and r.R.shape == (3, 3) and np.allclose(r.U @ r.R, Ph, atol=1e-10)           # P_hat = U R exactly
    assert np.allclose(r.outside_span, 0, atol=1e-10)
    assert r.abs_det == pytest.approx(np.sqrt(np.linalg.det(Ph.T @ Ph)))                                         # independent of the SVD and its signs
    assert np.allclose(np.sort(r.singular_values), np.sort(np.sqrt(np.linalg.eigvalsh(Ph.T @ Ph))))
    assert np.allclose(r.Q @ r.S, r.R) and np.allclose(r.Q.T @ r.Q, np.eye(3)) and np.allclose(r.S, r.S.T) and np.all(np.linalg.eigvalsh(r.S) > 0)
    assert np.allclose(np.diag(r.angles_deg), 0, atol=1e-3) and r.angles_deg[0, 1] == pytest.approx(np.degrees(np.arccos(Ph[:, 0] @ Ph[:, 1])))
    assert np.allclose(r.elution['outside_span'], 0, atol=1e-8) and r.elution['abs_det'] > 0 and r.elution['Q'].shape == (3, 3)
    assert r.negative_entries[1] == P.size and "RMatrix(k=3" in repr(r) and isinstance(r.to_dict()['R'], list)


@pytest.mark.fast
def test_the_sign_convention_and_the_conventions_that_can_be_chosen():
    q, P, C, M = _model()
    r = compute_r_matrix(M, P)
    assert r.elution is None and (r.U[:, 0] @ (P / np.linalg.norm(P, axis=0))).sum() > 0
    assert r.U[:, 1] @ (P[:, 0] / np.linalg.norm(P[:, 0])) > 0 and r.U[:, 2] @ (P[:, 0] / np.linalg.norm(P[:, 0])) > 0
    flipped = compute_r_matrix(-M, P)                                                                       # a sign of the data changes nothing that matters
    assert flipped.abs_det == pytest.approx(r.abs_det) and np.allclose(flipped.singular_values, r.singular_values)
    split = compute_r_matrix(M, P, singular_values="split")
    assert split.R.shape == (3, 3) and np.allclose(split.outside_span, 0, atol=1e-10) and split.abs_det != pytest.approx(r.abs_det)
    E = 0.01 * (1 + 3 * np.exp(-q / 0.05))[:, None] * np.ones_like(M)
    weighted = compute_r_matrix(M, P, E=E, weighted=True)
    assert weighted.options['weighted'] and np.allclose(weighted.outside_span, 0, atol=1e-10)                  # exact model: still in the span
    with pytest.raises(ValueError, match="needs the error"):
        compute_r_matrix(M, P, weighted=True)
    with pytest.raises(ValueError, match="singular_values"):
        compute_r_matrix(M, P, singular_values="even")


@pytest.mark.fast
def test_the_nonnegativity_window_holds_the_components_it_contains():
    q, P, C, M = _model(k=2)
    r = compute_r_matrix(M, P)
    lo, hi = r.nonnegativity_window_deg['strict']
    assert lo <= hi and r.nonnegativity_window_deg['tol_1pct'][0] <= lo and r.nonnegativity_window_deg['tol_1pct'][1] >= hi
    assert compute_r_matrix(M[:, :], P[:, :1]).nonnegativity_window_deg is None                               # one component: no plane


@pytest.mark.fast
def test_get_r_matrix_of_a_decomposition():
    import molass
    from molass.Testing import simulate_tiny
    molass.set_progress(False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d = simulate_tiny().trimmed_copy().corrected_copy().quick_decomposition(num_components=2)
        r = d.get_r_matrix()
        w = d.get_r_matrix(weighted=True, singular_values="split", include_elution=False)
    P = d.get_xr_matrices().P
    assert r.R.shape == (2, 2) and np.all(np.isfinite(r.outside_span)) and np.all(r.outside_span < 0.5)        # noisy data: the profiles are nearly in the span
    assert r.elution is not None and w.elution is None and w.options['singular_values'] == 'split'
    assert 0 < r.abs_det <= 1.0 + 1e-9 and r.angles_deg[0, 1] > 0
