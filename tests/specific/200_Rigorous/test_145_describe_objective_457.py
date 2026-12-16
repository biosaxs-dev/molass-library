"""
describe_objective(): the terms, weights, flags and functions of the rigorous objective, read from the code that runs (molass-library#457).
"""
from types import SimpleNamespace

import pytest

from molass.Rigorous import describe_objective


def test_the_weights_listed_are_the_weights_used():
    from molass_legacy.Optimizer.FvSynthesizer import VALUE_WEIGHTS7
    d = describe_objective()
    major = d.major()
    assert [t.weight for t in major] == list(VALUE_WEIGHTS7)
    assert sum(t.weight for t in major) == pytest.approx(1.0)
    assert "sum to 1" in d.synthesis


def test_the_names_are_those_of_the_optimizer():
    from molass_legacy.Optimizer.BasicOptimizer import BasicOptimizer
    names = BasicOptimizer.get_score_names(SimpleNamespace(NUM_MAJOR_SCORES=7, apply_rg_discreteness=False, apply_mw_integrity=False))
    assert [t.name for t in describe_objective().terms] == names


def test_the_default_guinier_term_is_the_rg_curve_deviation():
    t = describe_objective().term("Guinier_deviation")
    assert "compute_rgcurve_deviation" in t.computed_by and "compute_deviation (" not in t.computed_by
    assert "USE_RGCURVE_DEVIATION" in t.controlled_by and "default" in t.note
    assert "Guinier_deviation" in str(describe_objective()) and "compute_rgcurve_deviation" in str(describe_objective())


def test_the_flags_are_read_when_called(monkeypatch):
    import molass_legacy.Optimizer.BasicOptimizer as B
    monkeypatch.setattr(B, "USE_RGCURVE_DEVIATION", False)
    monkeypatch.setattr(B, "EVAL_PEAK_DEVIATION", True)
    d = describe_objective()
    assert "compute_deviation (" in d.term("Guinier_deviation").computed_by and "compute_rgcurve_deviation" not in d.term("Guinier_deviation").computed_by
    assert "compute_peak_deviation" in d.term("order_penalty").computed_by and d.flags["EVAL_PEAK_DEVIATION"] is True
    assert d.term("order_penalty").note == ""
    monkeypatch.setattr(B, "USE_RGCURVE_DEVIATION", True)
    monkeypatch.setattr(B, "EVAL_PEAK_DEVIATION", False)
    assert "switched off" in describe_objective().term("order_penalty").note


def test_the_discreteness_terms_use_the_eight_weights():
    from molass_legacy.Optimizer.FvSynthesizer import VALUE_WEIGHTS8
    d = describe_objective(SimpleNamespace(apply_rg_discreteness=True, apply_mw_integrity=False, kratky_smoothness=True))
    assert [t.weight for t in d.major()] == list(VALUE_WEIGHTS8)
    assert "spread of their differences" in d.term("Kratky_smoothness").computed_by
