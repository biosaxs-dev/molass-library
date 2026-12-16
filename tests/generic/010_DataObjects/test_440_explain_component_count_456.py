"""
explain_component_count(): why the EGH peeling gives this number of components (molass-library#456).
"""
import pytest
from molass import get_version
get_version(toml_only=True)
from molass.Decompose.Recommend import ComponentCountExplanation


def _corrected(path):
    from molass.DataObjects import SecSaxsData as SSD
    return SSD(path).trimmed_copy().corrected_copy()


@pytest.fixture(scope="module")
def sample3():
    from molass_data import SAMPLE3
    return _corrected(SAMPLE3)


@pytest.fixture(scope="module")
def sample1():
    from molass_data import SAMPLE1
    return _corrected(SAMPLE1)


@pytest.fixture(scope="module")
def cytc():
    benchmarks = pytest.importorskip("molass_benchmarks")
    return _corrected(benchmarks.CYTC_INTERPARTICLE)


def test_sample3_pair_of_1_221_is_merged_into_one_component(sample3):
    e = sample3.explain_component_count()
    assert isinstance(e, ComponentCountExplanation)
    assert e.num_peaks == 3 and e.num_components == 1 and e.clusters == [[0, 1, 2]]
    assert e.pairs[0]["ratio"] == pytest.approx(1.221, abs=0.005) and e.pairs[0]["merged"]
    assert "merged" in str(e) and "1.221" in str(e)


def test_cytochrome_c_pair_of_1_33_is_kept_apart_and_the_fronting_is_visible(cytc):
    e = cytc.explain_component_count()
    assert e.num_peaks == 3 and e.num_components == 2 and e.clusters == [[0], [1, 2]]
    assert e.pairs[0]["ratio"] == pytest.approx(1.33, abs=0.01) and not e.pairs[0]["merged"]
    assert e.dominant["fronting"] and e.dominant["free_tau_over_sigma"] == pytest.approx(-0.72, abs=0.1)     # molass-library#454
    assert "fronting" in str(e) and "kept apart" in str(e)


def test_a_symmetric_main_peak_is_not_called_fronting(sample1):
    e = sample1.explain_component_count()
    assert not e.dominant["fronting"] and abs(e.dominant["free_tau_over_sigma"]) < 0.05
    assert "fronting" not in str(e)


def test_it_agrees_with_the_recommendation(sample1, sample3, cytc):
    for corrected in (sample1, sample3, cytc):
        opts = corrected.recommend_decomposition_options()
        e = corrected.explain_component_count()
        assert e.num_components == opts["num_components"]
        if "xr_peakpositions" in opts:
            assert e.positions == opts["xr_peakpositions"]


def test_the_threshold_is_an_argument(cytc):
    assert cytc.explain_component_count(egh_overlap_threshold=1.4).num_components == 1
    assert cytc.explain_component_count(egh_overlap_threshold=1.4).pairs[0]["merged"]


def test_no_peak_found_gives_an_empty_explanation(sample1, monkeypatch):
    import molass.Peaks.EghPeeler as peeler
    monkeypatch.setattr(peeler, "egh_peel", lambda x, y, *a, **k: [])
    e = sample1.explain_component_count()
    assert e.num_components == 0 and e.peaks == [] and e.dominant is None
