"""molass-library#335: RunInfo.is_done / wait_until_done mean the same for every kind of run."""
import threading
import time

import pytest

from molass.Rigorous.RunInfo import RunInfo


def _ri():
    return RunInfo(ssd=None, optimizer=None, dsets=None, init_params=None)


class _Proc:
    def __init__(self, returncode=None):
        self.returncode = returncode

    def poll(self):
        return self.returncode

    def wait(self, timeout=None):
        return self.returncode


def test_fresh_run_without_information_is_not_done():
    ri = _ri()
    assert ri.is_done is False
    assert ri.wait_until_done(timeout=0.1, poll_interval=0.02) is False


def test_synchronous_in_process_run_is_done_once_it_has_a_result():
    ri = _ri()
    ri.in_process_result = object()
    assert ri.is_done is True and ri.wait_until_done(timeout=1) is True


def test_subprocess_run_done_when_the_process_exits():
    ri = _ri()
    ri._subprocess_process = _Proc(None)
    assert ri.is_done is False
    assert ri.wait_until_done(timeout=0.2, poll_interval=0.05) is False
    ri._subprocess_process.returncode = 0
    assert ri.is_done is True and ri.wait_until_done(timeout=1) is True


def test_failed_subprocess_run_counts_as_done():
    ri = _ri()
    ri._subprocess_process = _Proc(1)
    assert ri.is_done is True
    assert ri.live_status()["phase"] == "failed"


@pytest.mark.parametrize("returncode, expected", [(0, "completed"), (1, "failed")])
@pytest.mark.parametrize("has_work_folder", [False, True])
def test_wait_records_the_actual_subprocess_result(tmp_path, returncode, expected, has_work_folder):
    from molass.Rigorous.RunRegistry import read_manifest, write_run_manifest

    analysis = tmp_path / "analysis"
    analysis.mkdir()
    write_run_manifest(str(analysis), status="running", phase="optimizing")
    ri = _ri()
    ri.analysis_folder = str(analysis)
    if has_work_folder:
        work = tmp_path / "work"
        work.mkdir()
        write_run_manifest(str(work), status="running", phase="optimizing")
        ri.work_folder = str(work)
    ri._subprocess_process = _Proc(returncode)

    assert ri.wait() is True
    for folder in ([analysis, work] if has_work_folder else [analysis]):
        manifest = read_manifest(str(folder))
        assert (manifest["status"], manifest["phase"], manifest["subprocess_returncode"]) == (expected, "finished", returncode)


def test_wait_records_the_returncode_of_a_real_subprocess(tmp_path):
    import subprocess
    import sys
    from molass.Rigorous.RunRegistry import read_manifest, write_run_manifest

    write_run_manifest(str(tmp_path), status="running")
    ri = _ri()
    ri.analysis_folder = str(tmp_path)
    ri._subprocess_process = subprocess.Popen([sys.executable, "-c", "raise SystemExit(7)"])
    assert ri.wait(timeout=10) is True
    manifest = read_manifest(str(tmp_path))
    assert (manifest["status"], manifest["phase"], manifest["subprocess_returncode"]) == ("failed", "finished", 7)


def test_wait_warns_when_a_manifest_cannot_be_written(tmp_path):
    ri = _ri()
    ri.analysis_folder = str(tmp_path / "missing")
    ri._subprocess_process = _Proc(1)
    with pytest.warns(UserWarning, match="Could not update the subprocess result"):
        assert ri.wait() is True


@pytest.mark.parametrize("returncode", [None, 1])
def test_wait_records_a_process_that_exits_during_timeout(tmp_path, returncode):
    from subprocess import TimeoutExpired
    from molass.Rigorous.RunRegistry import read_manifest, write_run_manifest

    class TimedOutProcess(_Proc):
        def wait(self, timeout=None):
            raise TimeoutExpired("optimizer", timeout)

    write_run_manifest(str(tmp_path), status="running")
    ri = _ri()
    ri.analysis_folder = str(tmp_path)
    ri._subprocess_process = TimedOutProcess(returncode)
    assert ri.wait(timeout=1) is (returncode is not None)
    manifest = read_manifest(str(tmp_path))
    assert manifest["status"] == ("running" if returncode is None else "failed")


def test_live_status_corrects_a_completed_manifest_with_a_failed_process(tmp_path):
    from molass.Rigorous.RunRegistry import read_manifest, write_run_manifest

    write_run_manifest(str(tmp_path), status="completed", phase="optimizing", subprocess_returncode=1)
    ri = _ri()
    ri.analysis_folder = str(tmp_path)
    ri._subprocess_process = _Proc(1)
    assert ri.live_status()["phase"] == "failed"
    manifest = read_manifest(str(tmp_path))
    assert manifest["status"] == "failed" and manifest["phase"] == "finished"


def test_resume_clears_the_previous_subprocess_returncode(tmp_path):
    from molass.Rigorous.RunRegistry import read_manifest, write_run_manifest

    write_run_manifest(str(tmp_path), status="failed", subprocess_returncode=1)
    ri = _ri()
    ri.analysis_folder = str(tmp_path)
    ri.update_manifest_on_resume("new-work-folder")
    manifest = read_manifest(str(tmp_path))
    assert manifest["status"] == "running" and manifest["subprocess_returncode"] is None


def test_async_in_process_run_done_when_the_thread_ends():
    ri = _ri()
    ri._async_thread = threading.Thread(target=time.sleep, args=(0.4,))
    ri._async_thread.start()
    assert ri.is_done is False
    assert ri.wait_until_done(timeout=0.05, poll_interval=0.02) is False
    assert ri.wait_until_done(timeout=5, poll_interval=0.05) is True
    assert ri.is_done is True


def test_async_error_is_raised():
    ri = _ri()
    ri._async_error = ValueError("boom")
    with pytest.raises(RuntimeError, match="Async optimizer failed"):
        ri.wait_until_done(timeout=1)
