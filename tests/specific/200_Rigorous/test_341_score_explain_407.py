"""molass-library#407: SV saturates (documented, ``sv_saturated``), ``Score.explain()`` splits fv into its terms, and an invalid evaluation says so."""
import numpy as np
import pytest

from molass.Rigorous.CurrentStateUtils import fv_to_sv
from molass.Rigorous.Score import Score, unpack_objective_result, BAD_PARAMS_RETURN

NAMES = ["XR_2D_fitting", "XR_LRF_residual", "UV_2D_fitting", "UV_LRF_residual", "Guinier_deviation", "Kratky_smoothness", "SEC_conformance"]


def _score(values, penalties=0.0, **kwargs):
    from molass_legacy.Optimizer.FvSynthesizer import synthesize
    fv = float(synthesize(np.array(values), positive_elevate=3)) + penalties
    return Score(fv=fv, sv=float(fv_to_sv(fv)), breakdown={'fv': fv, 'scores': dict(zip(NAMES, values))}, optimizer=None, **kwargs)


def test_sv_saturates_and_the_score_says_so():
    assert fv_to_sv(3.0) == pytest.approx(-97.80, abs=0.01) and fv_to_sv(5.0) == pytest.approx(-99.89, abs=0.01)
    assert round(float(fv_to_sv(8.0)), 2) == round(float(fv_to_sv(730.98)), 2) == -100.0           # the two starts of the issue look the same
    assert not _score([-1.0] * 7).sv_saturated and _score([8.0] * 7).sv_saturated and _score([800.0] * 7).sv_saturated


def test_explain_splits_fv_into_the_weighted_scores_and_the_penalties():
    values = [0.5, 0.1, 6.0, 0.2, 0.3, 0.4, 0.1]                                # the UV 2D fit is far worse than the rest
    out = _score(values, penalties=0.4).explain()
    assert out['valid'] and out['dominant'] == "UV_2D_fitting"
    assert [t['name'] for t in out['terms']] == NAMES and sum(t['share'] for t in out['terms']) == pytest.approx(1.0)
    assert max(out['terms'], key=lambda t: t['share'])['name'] == "UV_2D_fitting" and out['terms'][2]['share'] > 0.6
    assert out['penalties'] == pytest.approx(0.4)
    assert "UV_2D_fitting" in out['text'] and "penalties add +0.4" in out['text']
    assert _score([8.0] * 7).explain()['sv_saturated'] and "saturated" in _score([8.0] * 7).explain()['text']


def test_an_invalid_evaluation_is_reported_not_scored():
    for result in ((1e8, np.zeros(7)), 1e8, (1e8,), (float('nan'), np.ones(7))):
        fv, scores, valid, reason = unpack_objective_result(result)
        assert not valid and reason
    fv, scores, valid, reason = unpack_objective_result((-1.2, np.arange(7.0)))
    assert valid and reason is None and fv == -1.2 and len(scores) == 7
    bad = Score(fv=BAD_PARAMS_RETURN, sv=-100.0, breakdown={'fv': BAD_PARAMS_RETURN, 'scores': {}}, optimizer=None,
                valid=False, reason="the objective function returned the bad-parameters value 1e+08: ...")
    out = bad.explain()
    assert not out['valid'] and out['terms'] == [] and out['text'].startswith("invalid evaluation") and bad.snapshot().valid is False
