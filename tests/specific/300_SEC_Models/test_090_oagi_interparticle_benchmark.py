"""
OAGI_INTERPARTICLE (molass_benchmarks 0.2.0, the measured 20180526/OAGI): the real-data behaviour that the library
relies on, without the local data folder: the recommendation, the model-free peak shape (#431) and the fit-quality
verdict of the EDM upgrade (#426, #427). The numbers are those of molass-researcher experiment 68 and of molass 1.3.0.
"""
import warnings

import pytest

mb = pytest.importorskip("molass_benchmarks")
if not hasattr(mb, "OAGI_INTERPARTICLE"):
    pytest.skip("needs molass_benchmarks 0.2.0 (OAGI_INTERPARTICLE)", allow_module_level=True)

from molass.DataObjects import SecSaxsData as SSD


@pytest.fixture(scope="module")
def corrected():
    return SSD(mb.OAGI_INTERPARTICLE).trimmed_copy().corrected_copy()


@pytest.fixture(scope="module")
def egh(corrected):
    return corrected.quick_decomposition(**corrected.recommend_decomposition_options())


def test_the_recommendation_is_two_peaks_with_the_ranks_hint(corrected):
    opts = corrected.recommend_decomposition_options()
    assert opts["num_components"] == 2 and list(opts["ranks"]) == [2, 2]
    assert [abs(p - q) <= 6 for p, q in zip(opts["xr_peakpositions"], (186, 277))] == [True, True]


def test_the_main_peak_fronts_in_xr_and_uv(corrected):
    for data in (corrected.xr, corrected.uv):
        shape = data.peak_shape()
        assert 0.45 < shape["As50"] < 0.65        # 0.56, as SAMPLE3
        assert shape["snr"] > 20


def test_the_egh_start_has_a_fronting_first_component(egh):
    taus = [c.param_dict()["tau"] / c.param_dict()["sigma"] for c in egh.xr_ccurves]
    assert taus[0] < -0.1                  # -0.19 here (-0.36 for quick_decomposition(num_components=2))
    assert egh.fit_quality()["verdict"] == "ok"


def test_the_edm_upgrade_is_not_collapsed_and_says_nothing(egh):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        edm = egh.upgrade("EDM", suppress_positive_b_warning=True)
    quality = edm.fit_quality()
    assert quality["verdict"] == "ok" and quality["finite"]
    assert min(quality["height_ratios"]) > 0.5       # a collapsed component is 0.00-0.03 of its EGH peak (#426)
    assert quality["residual_ratio"] < 1.0           # 0.69 with molass 1.3.0
    assert not [w for w in caught if "fit is poor" in str(w.message) or "fit failed" in str(w.message)]


def test_rank2_report_reads_the_lower_q_plot_of_oagi_as_straightened_not_bent_435(egh):
    n = egh.num_components
    before = egh.xr_ranks
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with egh.using_ranks([2] * n):
            report = egh.rank2_report()
    assert egh.xr_ranks == before                                 # the shared fixture is left as it was
    for k, entry in report.items():
        ext = entry["extensibility"]
        assert ext is not None and ext["status"] == "improved"    # D1 -6 % and -7 % at rank 1, -0.4 % and -2.5 % corrected (the author saw the bend in the GUI)
        assert "rank2_adds_bend" not in [f.code for f in entry["findings"]]


def test_oagi_is_not_cut_by_the_data_boundary_436(corrected, egh):
    t = corrected.xr.peak_truncation()
    assert not t["truncated_start"] and not t["truncated_end"]
    assert not any("elution ends" in reason or "data start" in reason for reason in corrected.recommend_decomposition_options().reasons)
