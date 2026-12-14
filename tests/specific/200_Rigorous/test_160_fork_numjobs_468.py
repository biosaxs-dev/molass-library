"""
fork_analysis checks num_jobs against async_ before the slow load and gives a rough run time (molass-library#468).
"""
import pytest
from molass.Rigorous import ForkAnalysis as FA


class _Info:
    manifest = {'seconds_per_callback': 70.9}


def _plan(niter, num_jobs):
    return FA.ForkPlan(source_folder='a', new_folder='b', source_model='egh', model='egh', seed='best', seed_params=None,
                       seeded_from=None, recipe={}, decomposition=None, kwargs={'niter': niter, 'num_jobs': num_jobs}, info=_Info())


def test_estimated_seconds_is_rate_times_iterations_times_jobs():
    assert _plan(20, 10).estimated_seconds == pytest.approx(70.9 * 20 * 10)
    assert "about 236 min" in repr(_plan(20, 10))


def test_no_rate_no_estimate():
    p = _plan(20, 1)
    p.info = type('I', (), {'manifest': None})()
    assert p.estimated_seconds is None


def test_num_jobs_without_async_false_fails_before_the_source_is_read(tmp_path):
    src = tmp_path / "src" / "optimized"
    src.mkdir(parents=True)
    (src / "recipe.json").write_text('{"model": "egh"}')
    with pytest.raises(ValueError, match="num_jobs > 1 requires async_=False"):
        FA.plan_fork(str(tmp_path / "src"), str(tmp_path / "new"), optimize_kwargs={'num_jobs': 10})
