"""molass-library#489: known truth on the geometry of a real data set (bundled SAMPLE3), EDM elution, interaction, oracle curve, noise calibration."""
import warnings

import numpy as np
import pytest

from molass.SAXS.ErrorModel import calibrate_scale, sedlak_sigma
from molass.SAXS.Models.Simple import guinier_porod
from molass.Testing import Interaction, Species, simulate_ssd, truth_curves

EDM_S3 = (29.12084, 0.65336, 0.49324, -0.54831, 0.20093, 0.16857, 5.09653)     # upgrade('edm') of SAMPLE3 (experiment 95)


def profile(q, rg):
    return guinier_porod(np.asarray(q, float), 1.0, rg, 4.0)


@pytest.fixture(scope="module")
def real():
    import molass_data
    from molass.DataObjects import SecSaxsData as SSD
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return SSD(molass_data.SAMPLE3).trimmed_copy()


@pytest.mark.fast
def test_the_calibrated_scale_reproduces_the_error_it_was_fitted_to():
    q = np.linspace(0.01, 0.35, 400)
    I = profile(q, 30.0)
    E = sedlak_sigma(I, q, scale=30.0)
    assert calibrate_scale(I, q, E).scale == pytest.approx(30.0)
    doubled = calibrate_scale(I, q, 2 * E)
    assert doubled.scale == pytest.approx(7.5) and doubled.ratio == pytest.approx(np.ones_like(q))


@pytest.mark.fast
def test_the_interaction_acts_through_the_total_or_the_own_concentration():
    from molass.Testing.Simulator import clean_signals
    q = np.linspace(0.01, 0.1, 30)
    a = Species(amp=1.0, center=50, sigma=8, mass=1.0, rg=30.0)
    b = Species(amp=0.5, center=70, sigma=8, mass=1.0, rg=20.0)
    frames = np.arange(120)
    plain = clean_signals([a, b], qv=q, xr_frames=frames)[0]
    ratios = {through: clean_signals([b], qv=q, xr_frames=frames, interaction=Interaction(0.3, 40.0, through=through))[0]
              for through in ("total", "own")}
    assert np.allclose(ratios["total"], ratios["own"])                                  # one species: its own is the total
    two = {through: clean_signals([a, b], qv=q, xr_frames=frames, interaction=Interaction(0.3, 40.0, through=through))[0]
           for through in ("total", "own")}
    assert two["total"][0, 60] < two["own"][0, 60]                                      # the neighbour is felt only through the total
    both = two["total"]
    low = q * 2 * 40.0 < 4.4                                                            # S(q) oscillates above that
    assert np.all(both[low] <= plain[low] + 1e-12) and both[0, 50] < 0.75 * plain[0, 50]   # repulsive, strongest at low q
    assert np.any(both[~low, 50] > plain[~low, 50])
    py = Interaction(0.3, 40.0, kind="percus_yevick")
    from molass.Testing import hard_sphere_B
    q0 = np.array([py.Q_CAL])
    assert py.factor(q0, [1.0])[0, 0] == pytest.approx(1 + hard_sphere_B(q0, np.ones(1), 0.3, 40.0)[0])
    with pytest.raises(ValueError):
        Interaction(0.3, 40.0, through="mine")


@pytest.mark.fast
def test_a_species_with_an_edm_curve_is_fronting_and_has_peak_height_amp(real):
    species = Species.from_curve(("edm", EDM_S3), rg=33.0, amp=0.2, frames=real.xr.jv)
    y = species.elution(np.asarray(real.xr.jv, float))
    assert y.max() == pytest.approx(0.2, rel=1e-3) and species.center == pytest.approx(real.xr.jv[np.argmax(y)], abs=1)
    half = np.flatnonzero(y >= 0.5 * y.max())
    peak = int(np.argmax(y))
    assert peak - half[0] > half[-1] - peak                        # the front is longer than the tail


def test_the_truth_on_real_geometry_is_recovered_with_the_oracle_curve(real):
    j = int(np.argmax(real.xr.M.sum(axis=0)))
    scale = calibrate_scale(real.xr.M, real.xr.qv, real.xr.E).scale
    species = Species.from_curve(("edm", EDM_S3), rg=33.0, amp=0.22, frames=real.xr.jv,
                                 shape=lambda q, rg: profile(q, rg))
    ssd = simulate_ssd([species], like=real, interaction=Interaction(K=0.3, R_eff=122.0),
                       xr_error_model=lambda I, q: sedlak_sigma(I, q, scale=scale), seed=1)
    assert ssd.xr.M.shape == real.xr.M.shape and np.array_equal(ssd.xr.qv, real.xr.qv) and np.array_equal(ssd.xr.jv, real.xr.jv)
    assert int(np.argmax(ssd.xr.M.sum(axis=0))) == pytest.approx(j, abs=20)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        decomp = ssd.corrected_copy().quick_decomposition(num_components=1)
        oracle = decomp.with_ccurves(truth_curves(ssd.simulation_truth, decomp.xr_icurve.x))
        oracle.update_xr_ranks([2])
        oracle.set_rank2_method("soft_bounded", refine_c=False)
        rg = oracle.get_rgs()[0]
        curve = oracle.get_xr_matrices()[1][0]
    assert rg == pytest.approx(33.0, abs=1.0)
    assert np.corrcoef(curve, species.elution(np.asarray(decomp.xr_icurve.x, float)))[0, 1] > 0.999
    assert decomp.xr_ccurves[0].model == "egh"                     # the original is unchanged
    with pytest.raises(ValueError):
        decomp.with_ccurves([np.ones(3)])
