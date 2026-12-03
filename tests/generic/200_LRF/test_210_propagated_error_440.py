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
