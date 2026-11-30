"""A zero or non-finite component curve (a failed model fit) gives a clear error in the rank-2 correction, not 'SVD did not converge' (molass-library#426)."""
from types import SimpleNamespace

import numpy as np
import pytest

from molass.LowRank.LowRankInfo import check_component_curve
from molass.LowRank.SoftBoundedLrf import apply_soft_bounded_lrf
from molass.LowRank.BoundedLrf import apply_bounded_lrf

NQ, NF = 120, 80
QV = np.linspace(0.01, 0.3, NQ)
E = np.full((NQ, NF), 0.01)
M = np.abs(np.random.default_rng(0).standard_normal((NQ, NF))) + 1.0
SEED = [SimpleNamespace(Rg=33.0)]


def _curve(kind):
    j = np.arange(NF, dtype=float)
    c = np.exp(-0.5 * ((j - 30) / 8) ** 2)
    if kind == "zero":
        return np.zeros(NF)
    if kind == "nan":
        c[10] = np.nan
        return c
    return c


@pytest.mark.fast
def test_the_check_names_the_component_and_passes_a_healthy_curve():
    check_component_curve(_curve("ok"), 0)
    for kind in ("zero", "nan"):
        with pytest.raises(ValueError, match=r"component 2 is zero or not finite.*failed"):
            check_component_curve(_curve(kind), 2)


@pytest.mark.fast
@pytest.mark.parametrize("kind", ["zero", "nan"])
def test_the_soft_bounded_lrf_raises_a_clear_error_for_a_failed_curve(kind):
    C_full = np.array([_curve(kind), _curve("ok") ** 2])
    P_full = np.abs(np.random.default_rng(1).standard_normal((NQ, 2)))
    with pytest.raises(ValueError, match="zero or not finite"):
        apply_soft_bounded_lrf(QV, M, E, C_full, P_full, [2], SEED)


@pytest.mark.fast
@pytest.mark.parametrize("kind", ["zero", "nan"])
def test_the_bounded_lrf_raises_a_clear_error_for_a_failed_curve(kind):
    C_full = np.array([_curve(kind), _curve("ok") ** 2])
    P_full = np.abs(np.random.default_rng(1).standard_normal((NQ, 2)))
    with pytest.raises(ValueError, match="zero or not finite"):
        apply_bounded_lrf(QV, P_full, C_full, [2], SEED)
