"""molass-library#405 and #406: the recipe pipeline with other quick-decomposition hints (no folder, no finished job), the guard against
``quick_decomposition`` on uncorrected data, and the clear error when the quick decomposition returns another number of components."""
import json
import os
import warnings
from types import SimpleNamespace

import numpy as np
import pytest

from molass.Rigorous.RecipeRunner import merge_decomp_params, decomposition_from_recipe, rebuild_decomposition_from_recipe

RECIPE = {"num_components": 2, "model": "egh", "method": "bh", "decomp_params": {}, "baseline_params": {}}


def _trimmed():
    import molass
    from molass.Testing import simulate_tiny
    molass.set_progress(False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return simulate_tiny().trimmed_copy()


def test_hints_replace_remove_and_exclude_each_other():
    base = {"proportions": [1, 2], "rg_order_weight": 0.1, "other": 1}
    assert merge_decomp_params(base, None) == base and merge_decomp_params(base, {}) == base
    assert merge_decomp_params(base, {"proportions": [3, 1]}) == {"proportions": [3, 1], "rg_order_weight": 0.1, "other": 1}
    assert merge_decomp_params(base, {"xr_peakpositions": [20, 50]}) == {"xr_peakpositions": [20, 50], "other": 1}      # excludes proportions
    assert merge_decomp_params({"xr_peakpositions": [1, 2]}, {"proportions": [1, 1]}) == {"proportions": [1, 1]}
    assert merge_decomp_params(base, {"other": None, "extra": 5}) == {"proportions": [1, 2], "rg_order_weight": 0.1, "extra": 5}
    assert base["other"] == 1                                                                                           # not modified


def test_the_recipe_pipeline_runs_from_trimmed_data_with_other_hints():
    trimmed = _trimmed()
    assert not trimmed.is_corrected and trimmed.corrected_copy().is_corrected
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        same = decomposition_from_recipe(RECIPE, trimmed)
        direct = trimmed.corrected_copy().quick_decomposition(num_components=2)
        one = decomposition_from_recipe(RECIPE, trimmed, {"num_components": 1, "proportions": [1]})
    assert same.num_components == 2 and np.allclose(same.get_xr_matrices().P, direct.get_xr_matrices().P)        # the corrected pipeline
    assert one.num_components == 1


def test_the_analysis_info_runs_the_recipe_pipeline_and_knows_its_trimmed_data_is_uncorrected():
    from molass.Rigorous.AnalysisFolder import AnalysisInfo
    trimmed = _trimmed()
    info = AnalysisInfo("nowhere", None, None, None, None, trimmed, dict(RECIPE), [], None)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert info.quick_decomposition(num_components=2).num_components == 2
    with pytest.warns(UserWarning, match="baseline is not corrected"):                          # the trap of #406
        trimmed.quick_decomposition(num_components=2)
    from molass.Testing import simulate_tiny
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        simulate_tiny().quick_decomposition(num_components=2)
    assert not [w for w in caught if "baseline is not corrected" in str(w.message)]


def test_a_wrong_number_of_components_is_said_before_the_rest_of_the_rebuild():
    class _Corrected:
        def quick_decomposition(self, **kwargs):
            return SimpleNamespace(num_components=3)

    class _Trimmed:
        def corrected_copy(self, **kwargs):
            return _Corrected()

    recipe = dict(RECIPE, num_components=4, decomp_params={})
    with pytest.raises(ValueError, match="returned 3 components, the recipe asks for 4"):
        decomposition_from_recipe(recipe, _Trimmed())


def test_a_recipe_dict_without_data_names_the_missing_in_folder():
    with pytest.raises(FileNotFoundError, match="in_folder"):
        rebuild_decomposition_from_recipe(dict(RECIPE))


def _source(tmp_path, recipe):
    source = str(tmp_path / "analysis-A")
    os.makedirs(os.path.join(source, "optimized"))
    with open(os.path.join(source, "optimized", "recipe.json"), "w") as f:
        json.dump(recipe, f)
    return source


def test_a_sibling_fork_with_other_hints_needs_no_finished_job_and_records_the_change(tmp_path):
    from molass.Rigorous.ForkAnalysis import plan_fork
    trimmed = _trimmed()
    recipe = dict(RECIPE, decomp_params={"proportions": [1, 1]}, forked_changes={"decomp_params": {}}, note="old")
    source = _source(tmp_path, recipe)
    held = SimpleNamespace(recipe=recipe, trimmed=trimmed, decomp=None, result=None)          # what the GUI holds: no finished job
    new = str(tmp_path / "analysis-B")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        plan = plan_fork(source, new, decomp_params={"num_components": 1, "proportions": [1]}, info=held)
    assert plan.seed == 'none' and plan.seed_params is None and plan.model == 'egh' and plan.decomposition.num_components == 1
    r = plan.recipe
    assert r["decomp_params"] == {"proportions": [1]} and r["num_components"] == 1 and r["forked_from"] == os.path.abspath(source)
    assert r["forked_changes"] == {"decomp_params": {"proportions": {"from": [1, 1], "to": [1]}}}
    assert "note" not in r and plan.kwargs["seed_params"] is None and plan.kwargs["analysis_folder"] == os.path.abspath(new)
    assert not os.path.exists(new)
    with pytest.raises(ValueError, match="cannot be combined with a model change"):
        plan_fork(source, new, model="grm", decomp_params={"proportions": [1]}, info=held)
    with pytest.raises(ValueError, match="another start"):
        plan_fork(source, new, seed="best", decomp_params={"proportions": [1]}, info=held)


def test_a_fork_that_changes_the_number_of_components_drops_the_per_component_entries_of_the_recipe(tmp_path):
    """molass-library#492: ``fronting`` and ``xr_ranks`` of the source belong to its number of components."""
    from molass.Rigorous.ForkAnalysis import plan_fork
    trimmed = _trimmed()
    recipe = dict(RECIPE, decomp_params={"proportions": [1, 1]}, fronting=[True, True], xr_ranks=[1, 1])
    source = _source(tmp_path, recipe)
    held = SimpleNamespace(recipe=recipe, trimmed=trimmed, decomp=None, result=None)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fewer = plan_fork(source, str(tmp_path / "analysis-B"), decomp_params={"num_components": 1, "proportions": [1]}, info=held)
        same = plan_fork(source, str(tmp_path / "analysis-C"), decomp_params={"proportions": [1, 3]}, info=held)
    assert fewer.decomposition.num_components == 1
    assert "fronting" not in fewer.recipe and "xr_ranks" not in fewer.recipe
    assert fewer.recipe["forked_changes"]["dropped_per_component"] == ["fronting", "xr_ranks"]
    assert same.recipe["fronting"] == [True, True] and same.recipe["xr_ranks"] == [1, 1]            # the number is unchanged: they stay
    assert "dropped_per_component" not in same.recipe["forked_changes"]
