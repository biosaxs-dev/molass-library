"""AI-friendliness of the rigorous run API: a crashed subprocess is reported (#205), the seed (#408), threads and the settings folder
of the subprocess (#410), the stop request from outside (#409). No data and no optimizer are needed: the runner is replaced by a recorder."""
import json
import os

import pytest

import molass
from molass.Rigorous.RunInfo import RunInfo
from molass.Rigorous.RunRegistry import write_run_manifest, refresh_run_manifest, subprocess_error

TRACEBACK = (
    "Traceback (most recent call last):\n"
    "  File \"ForwardCompat.py\", line 10, in get_trimmed_curve\n"
    "ValueError: x and y should have a same length\n")


def _job(folder, name="000", callback=b"", stderr=TRACEBACK):
    job = os.path.join(folder, "optimized", "jobs", name)
    os.makedirs(job, exist_ok=True)
    with open(os.path.join(job, "callback.txt"), "wb") as f:
        f.write(callback)
    with open(os.path.join(job, "optimizer_stderr.txt"), "w") as f:
        f.write(stderr)
    return job


# -- #205 ------------------------------------------------------------------------------------------------------------

def test_a_subprocess_that_died_before_its_first_callback_is_reported(tmp_path):
    folder = str(tmp_path)
    _job(folder)
    write_run_manifest(folder, status="running", subprocess_pid=2 ** 30)       # no such process
    error = subprocess_error(folder)
    assert error["job"] == "000" and error["message"] == "ValueError: x and y should have a same length"
    manifest = refresh_run_manifest(folder)
    assert manifest["status"] == "failed" and manifest["status_source"] == "stderr" and "ValueError" in manifest["error"]
    status = RunInfo(ssd=None, optimizer=None, dsets=None, init_params=None, analysis_folder=folder).live_status()
    assert status["phase"] == "failed" and status["n_callbacks"] == 0
    assert "ValueError: x and y should have a same length" in status["error"] and "optimizer_stderr.txt" in status["error"]
    other = str(tmp_path / "other")                                     # live_status alone, without an earlier refresh
    _job(other)
    write_run_manifest(other, status="running", subprocess_pid=2 ** 30)
    assert RunInfo(ssd=None, optimizer=None, dsets=None, init_params=None, analysis_folder=other).live_status()["phase"] == "failed"


def test_a_live_process_or_a_callback_entry_or_a_plain_stderr_is_not_an_error(tmp_path):
    alive = str(tmp_path / "alive")
    _job(alive)
    write_run_manifest(alive, status="running", subprocess_pid=os.getpid())     # still running: warnings are not a crash
    assert refresh_run_manifest(alive)["status"] == "running" and "error" not in refresh_run_manifest(alive)
    started = str(tmp_path / "started")
    _job(started, callback=b"t=2026-01-01 12:00:00\nx=\n[ 1.0]\nf=-1.0\n")
    assert subprocess_error(started) is None
    quiet = str(tmp_path / "quiet")
    _job(quiet, stderr="UserWarning: something\n")
    assert subprocess_error(quiet) is None and subprocess_error(str(tmp_path / "nothing")) is None
    ok = RunInfo(ssd=None, optimizer=None, dsets=None, init_params=None, analysis_folder=started).live_status()
    assert ok["error"] is None


# -- #410: threads and the settings folder of the subprocess ------------------------------------------------------------

def test_the_settings_name_follows_the_analysis_folder(tmp_path):
    from molass.Rigorous.RigorousImplement import settings_name_for, launch_settings
    a, b = str(tmp_path / "analysis A"), str(tmp_path / "analysis B")
    assert settings_name_for(a) == settings_name_for(a) and settings_name_for(a) != settings_name_for(b)
    assert settings_name_for(a).startswith("analysis_A_") and os.sep not in settings_name_for(a) and "/" not in settings_name_for(a)
    assert launch_settings(None, a)[0] == {"MOLASS_SETTINGS_NAME": settings_name_for(a)}
    extra, info = launch_settings(2, a)
    assert extra["OMP_NUM_THREADS"] == extra["MKL_NUM_THREADS"] == extra["OPENBLAS_NUM_THREADS"] == "2" and info["threads"] == 2


def test_the_environment_reaches_the_subprocess_only(tmp_path, monkeypatch):
    import subprocess
    import sys
    import molass_legacy.Optimizer.BackRunner as backrunner
    from molass.Rigorous.RigorousImplement import optimizer_environment, launch_settings
    monkeypatch.delenv("MOLASS_SETTINGS_NAME", raising=False)
    monkeypatch.delenv("OMP_NUM_THREADS", raising=False)
    extra, _ = launch_settings(3, str(tmp_path / "an"))
    real = backrunner.subprocess
    code = "import os; print(os.environ.get('OMP_NUM_THREADS'), os.environ.get('MOLASS_SETTINGS_NAME'))"
    with optimizer_environment(extra):
        assert os.environ.get("MOLASS_SETTINGS_NAME") is None and os.environ.get("OMP_NUM_THREADS") is None      # this process is untouched
        out = backrunner.subprocess.Popen([sys.executable, "-c", code], stdout=subprocess.PIPE, env=os.environ.copy())
        text = out.communicate()[0].decode().split()
        assert backrunner.subprocess.PIPE is subprocess.PIPE                       # the rest of the module is forwarded
    assert text[0] == "3" and text[1] == extra["MOLASS_SETTINGS_NAME"] and backrunner.subprocess is real


def test_a_settings_name_set_by_the_caller_is_kept(tmp_path, monkeypatch):
    from molass.Rigorous.RigorousImplement import launch_settings
    monkeypatch.setenv("MOLASS_SETTINGS_NAME", "mine")
    extra, info = launch_settings(None, str(tmp_path))
    assert extra == {} and info == {"threads": None, "settings_name": "mine"}


# -- #409: the stop request -----------------------------------------------------------------------------------------------

def _analysis(tmp_path, n_jobs=0):
    folder = str(tmp_path / "analysis")
    for i in range(n_jobs):
        os.makedirs(os.path.join(folder, "optimized", "jobs", f"{i:03d}"))
    os.makedirs(os.path.join(folder, "optimized"), exist_ok=True)
    return folder


def test_a_stop_request_is_honored_before_the_job_after_the_given_one(tmp_path):
    from molass.Rigorous.StopRequest import stop_analysis, stop_wanted, read_stop_request, clear_stop_request
    folder = _analysis(tmp_path, n_jobs=2)                                       # jobs 000 and 001 exist
    assert not stop_wanted(folder) and read_stop_request(folder) is None
    stop_analysis(folder, after_job=2)
    assert not stop_wanted(folder)                                               # job 002 is the next one: it may start
    os.makedirs(os.path.join(folder, "optimized", "jobs", "002"))
    assert stop_wanted(folder)                                                   # 000-002 exist: job 003 must not start
    stop_analysis(folder)                                                        # no number: before the next job
    assert read_stop_request(folder)["after_job"] is None and stop_wanted(folder)
    assert clear_stop_request(folder) and not stop_wanted(folder) and not clear_stop_request(folder)
    with pytest.raises(ValueError, match="not an analysis folder"):
        stop_analysis(str(tmp_path / "nothing"))
    with pytest.raises(ValueError, match="after_job"):
        stop_analysis(folder, after_job=-1)


def test_analysis_status_shows_a_pending_stop_request(tmp_path):
    folder = _analysis(tmp_path, n_jobs=1)
    with open(os.path.join(folder, "optimized", "recipe.json"), "w") as f:
        json.dump(dict(model="egh", method="bh", num_components=3), f)
    with open(os.path.join(folder, "optimized", "jobs", "000", "callback.txt"), "w") as f:
        f.write("t=2026-01-01 12:00:00\nx=\n[ 1.0]\nf=-1.0\na=True\nc=0\n")
    assert molass.analysis_status(folder).stop_request is None
    molass.stop_analysis(folder, after_job=0)
    status = molass.analysis_status(folder)
    assert status.stop_request["after_job"] == 0 and "stop requested after job 000" in status.summary()


def test_force_terminates_an_optimizer_subprocess_but_not_another_program(tmp_path):
    import subprocess
    import sys
    import time
    folder = _analysis(tmp_path, n_jobs=1)
    sleeper = "import time; time.sleep(120)"
    optimizer = subprocess.Popen([sys.executable, "-c", sleeper + "  # optimizer_recipe.py"])
    other = subprocess.Popen([sys.executable, "-c", sleeper])
    try:
        write_run_manifest(folder, status="running", subprocess_pid=optimizer.pid)
        result = molass.stop_analysis(folder, force=True)
        assert result["terminated"] == [optimizer.pid] and result["requested"]["force"] is True
        assert optimizer.wait(timeout=10) is not None
        write_run_manifest(folder, status="running", subprocess_pid=other.pid)
        result = molass.stop_analysis(folder, force=True)
        assert result["terminated"] == [] and "does not look like an optimizer" in result["skipped"][0][1]
        assert other.poll() is None                                              # a reused pid is left alone
    finally:
        for p in (optimizer, other):
            if p.poll() is None:
                p.kill()


# -- #408, #410, #409 in a real (slow) run ----------------------------------------------------------------------------------------

def _decomposition():
    import contextlib
    import io
    import warnings
    from molass_data import SAMPLE1
    from molass.DataObjects import SecSaxsData as SSD
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        trimmed = SSD(SAMPLE1).trimmed_copy()
        return trimmed, trimmed.corrected_copy().quick_decomposition(num_components=3)


def test_the_seed_and_threads_are_checked_before_anything_is_made(tmp_path):
    trimmed, decomp = _decomposition()
    folder = str(tmp_path / "never")
    for kwargs, match in (({"seed": 1.5}, "seed must be an integer"), ({"seed": True}, "seed must be an integer"),
                          ({"threads": 0}, "threads must be a positive integer")):
        with pytest.raises(ValueError, match=match):
            decomp.optimize_rigorously(analysis_folder=folder, trimmed_ssd=trimmed, monitor=False, dry_run=True, **kwargs)
    assert decomp.optimize_rigorously(analysis_folder=folder, trimmed_ssd=trimmed, monitor=False, dry_run=True, seed=7, threads=2) is None
    assert not os.path.exists(folder)


@pytest.mark.slow
def test_a_run_uses_the_seed_the_threads_its_own_settings_folder_and_stops_on_request(tmp_path):
    trimmed, decomp = _decomposition()
    folder = str(tmp_path / "analysis-seed")
    asked = []

    def on_round_start(round_idx, num_jobs, run_info):
        if round_idx == 0:
            asked.append(molass.stop_analysis(folder, after_job=0))              # from "another process": only the file

    decomp.optimize_rigorously(method='DE', niter=1, async_=False, monitor=False, trimmed_ssd=trimmed, analysis_folder=folder,
                               num_jobs=3, on_round_start=on_round_start, seed=4321, threads=2)
    jobs = os.path.join(folder, "optimized", "jobs")
    assert sorted(os.listdir(jobs)) == ["000"] and asked                          # the stop request ended the loop after job 000 (#409)
    assert open(os.path.join(jobs, "000", "seed.txt")).read().strip() == "seed=4321"                    # the subprocess got the seed (#408)
    recipe = json.load(open(os.path.join(folder, "optimized", "recipe.json")))
    manifest = json.load(open(os.path.join(folder, "RUN_MANIFEST.json")))
    assert recipe["optimizer_seed"] == 4321 and manifest["seed"] == 4321
    assert manifest["threads"] == 2 and manifest["settings_name"].startswith("analysis-seed_")          # (#410)
    assert "stop requested after job 000" in molass.analysis_status(folder).summary()
    again = decomp.optimize_rigorously(method='DE', niter=1, async_=False, monitor=False, trimmed_ssd=trimmed,
                                       analysis_folder=str(tmp_path / "analysis-default"))
    assert open(os.path.join(tmp_path, "analysis-default", "optimized", "jobs", "000", "seed.txt")).read().strip() == "seed=1234"
    assert again is not None
