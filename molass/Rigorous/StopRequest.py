"""
    Rigorous.StopRequest.py

    Stop a chained run from outside its process (molass-library#409).

    ``RunInfo.stop()`` needs the live object of the process that started the run, ``stop_check`` has to be given before it starts, and a blocking
    ``optimize_rigorously(num_jobs=6, async_=False)`` has no handle. A stop request is a file instead::

        molass.stop_analysis("analysis-001")                  # no further job is started once the running one has ended
        molass.stop_analysis("analysis-001", after_job=2)     # the jobs 000, 001 and 002 are run, then no more
        molass.stop_analysis("analysis-001", force=True)      # also terminate the optimizer subprocess now

    The file is ``<analysis folder>/optimized/STOP`` (JSON: ``after_job``, ``requested``, ``force``). It is honored **between jobs** by the
    ``num_jobs`` loop of ``optimize_rigorously`` (before it starts a job, it stops when the request is there and the number of the job is greater
    than ``after_job``); the file stays, so that ``molass.analysis_status(folder)`` says that a stop was requested, and the next
    ``optimize_rigorously`` call for the folder (its first round) removes it. A run that is not a ``num_jobs`` loop (a single job, the
    auto-resume of the monitor) does not look at it: use ``force=True`` for those.
"""
import json
import os
from datetime import datetime, timezone

NAME = "STOP"


def stop_path(analysis_folder):
    return os.path.join(analysis_folder, "optimized", NAME)


def read_stop_request(analysis_folder):
    """The request as a dict (``after_job``, ``requested``, ``force``), or ``None``."""
    try:
        with open(stop_path(analysis_folder), "r", encoding="utf-8") as f:
            data = json.load(f)
    except (OSError, ValueError):
        return None if not os.path.exists(stop_path(analysis_folder)) else {"after_job": None, "requested": None, "force": False}
    return data if isinstance(data, dict) else {"after_job": None, "requested": None, "force": False}


def clear_stop_request(analysis_folder):
    """Remove a request; ``True`` if there was one."""
    try:
        os.remove(stop_path(analysis_folder))
        return True
    except OSError:
        return False


def next_job_index(analysis_folder):
    """The number of the job that would start next: the number of job folders there are."""
    try:
        jobs = os.path.join(analysis_folder, "optimized", "jobs")
        return sum(os.path.isdir(os.path.join(jobs, n)) for n in os.listdir(jobs))
    except OSError:
        return 0


def stop_wanted(analysis_folder):
    """Whether the next job must not be started: a request exists and its ``after_job`` (if any) is below the number of that job."""
    request = read_stop_request(analysis_folder)
    if request is None:
        return False
    after = request.get("after_job")
    return after is None or next_job_index(analysis_folder) > int(after)


def _manifest_pids(analysis_folder):
    """``(subprocess pids, launcher pid)`` named by ``RUN_MANIFEST.json`` of the folder and of its newest job."""
    from molass.Rigorous.RunRegistry import read_manifest
    subs, launcher = [], None
    manifest = read_manifest(analysis_folder) or {}
    if manifest.get("subprocess_pid") is not None:
        subs.append(int(manifest["subprocess_pid"]))
    launcher = manifest.get("pid")
    jobs = os.path.join(analysis_folder, "optimized", "jobs")
    try:
        newest = sorted(n for n in os.listdir(jobs) if os.path.isdir(os.path.join(jobs, n)))[-1]
        job_manifest = read_manifest(os.path.join(jobs, newest)) or {}
        if job_manifest.get("subprocess_pid") is not None and int(job_manifest["subprocess_pid"]) not in subs:
            subs.append(int(job_manifest["subprocess_pid"]))
    except (OSError, IndexError):
        pass
    return subs, launcher


def _terminate(pid):
    """Terminate the process and its children; ``True`` if it was alive."""
    import psutil
    try:
        process = psutil.Process(pid)
    except psutil.NoSuchProcess:
        return False
    victims = process.children(recursive=True) + [process]
    for p in victims:
        try:
            p.terminate()
        except psutil.NoSuchProcess:
            pass
    _gone, alive = psutil.wait_procs(victims, timeout=5)
    for p in alive:
        try:
            p.kill()
        except psutil.NoSuchProcess:
            pass
    return True


def stop_analysis(analysis_folder, after_job=None, force=False, launcher=False):
    """Ask a running analysis to stop; returns a dict of what was done.

    Parameters
    ----------
    analysis_folder : str
    after_job : int or None
        ``None``: stop before the next job is started (the running job ends normally). ``n``: run the jobs up to and including job ``n``
        (folder ``jobs/00n``), then stop.
    force : bool
        Also terminate the optimizer subprocess named in ``RUN_MANIFEST.json`` (``subprocess_pid``) and its children now, so that the job in
        flight ends with what it has written so far. The process must look like an optimizer (``optimizer`` in its command line): a pid that
        was reused by another program is left alone.
    launcher : bool
        With ``force``: also terminate the launching process (``pid`` of the manifest), unless it is the calling process. It may be a notebook
        kernel; use it for a script that runs ``num_jobs`` and does not honor the request.

    Returns
    -------
    dict
        ``requested`` (the request that was written), ``terminated`` (pids), ``skipped`` (pids that were not touched, with the reason).
    """
    analysis_folder = os.path.abspath(analysis_folder)
    if not os.path.isdir(os.path.join(analysis_folder, "optimized")):
        raise ValueError(f"{analysis_folder} is not an analysis folder (no 'optimized' folder)")
    if after_job is not None and (int(after_job) != after_job or after_job < 0):
        raise ValueError("after_job must be a non-negative job number (the 'NNN' of jobs/NNN) or None")
    request = {"after_job": None if after_job is None else int(after_job),
               "requested": datetime.now(timezone.utc).isoformat(timespec="seconds"), "force": bool(force)}
    with open(stop_path(analysis_folder), "w", encoding="utf-8") as f:
        json.dump(request, f)
    result = {"requested": request, "terminated": [], "skipped": []}
    if not force:
        return result
    import psutil
    subs, launching = _manifest_pids(analysis_folder)
    targets = [(pid, "optimizer") for pid in subs]
    if launcher and launching is not None:
        targets.append((int(launching), "launcher"))
    for pid, role in targets:
        if pid == os.getpid():
            result["skipped"].append((pid, "this is the calling process"))
            continue
        try:
            command = " ".join(psutil.Process(pid).cmdline())
        except psutil.Error:
            result["skipped"].append((pid, "not running"))
            continue
        if role == "optimizer" and "optimizer" not in command:
            result["skipped"].append((pid, f"does not look like an optimizer: {command[:80]}"))
            continue
        if _terminate(pid):
            result["terminated"].append(pid)
    return result
