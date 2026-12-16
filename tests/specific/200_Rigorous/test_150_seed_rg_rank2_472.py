"""
The Rg parameter of the start of a rigorous run: the apparent Rg (rank 1) for a component of rank 2 (molass-library#472, experiment 92).
"""
import pytest

import molass.Rigorous.SeedRg as SeedRg
from molass.Rigorous.SeedRg import seed_rg_params


@pytest.fixture(scope="module")
def sample3_rank2():
    from molass_data import SAMPLE3
    from molass.DataObjects import SecSaxsData as SSD
    corrected = SSD(SAMPLE3).trimmed_copy().corrected_copy()
    opts = corrected.recommend_decomposition_options()
    assert opts.get("ranks") == [2]
    return corrected.quick_decomposition(**opts)


def test_the_default_is_the_apparent_rg():
    assert SeedRg.MODE == "apparent"


def test_a_rank_2_component_starts_at_its_rank_1_guinier_rg(sample3_rank2):
    d = sample3_rank2
    corrected_rg = d.get_rgs()[0]
    with d.using_ranks([1] * d.num_components):
        rank1_rg = d.get_rgs()[0]
    assert corrected_rg != pytest.approx(rank1_rg, abs=0.01)         # the correction changes the Guinier Rg of SAMPLE3
    assert seed_rg_params(d) == [pytest.approx(rank1_rg)]
    assert seed_rg_params(d, "corrected") == [pytest.approx(corrected_rg)]
    assert d.xr_ranks == [2]                                           # the ranks are as they were


def test_rank_1_components_are_untouched(sample3_rank2):
    from molass_data import SAMPLE1
    from molass.DataObjects import SecSaxsData as SSD
    d1 = SSD(SAMPLE1).trimmed_copy().corrected_copy().quick_decomposition()
    assert seed_rg_params(d1) == [pytest.approx(v) for v in d1.get_rgs()]


def test_unknown_mode_is_refused(sample3_rank2):
    with pytest.raises(ValueError):
        seed_rg_params(sample3_rank2, "something")
