"""
Rigorous.CurrentStateUtils.py
"""
import os
import numpy as np
from collections import namedtuple
from molass_legacy._MOLASS.SerialSettings import get_setting
from molass_legacy.Optimizer.Scripting import get_params
from molass.LowRank.Decomposition import Decomposition
from molass.SEC.Models.UvComponentCurve import UvComponentCurve
from molass.Mapping.Mapping import Mapping

JobInfo = namedtuple('JobInfo', ['id', 'iterations', 'best_fv', 'timestamp', 'n_entries', 'n_nonfinite', 'first_fv'],
                     defaults=(None, 0, None))
JobConvergence = namedtuple('JobConvergence', ['id', 'evals', 'fvs', 'best_fv', 'best_sv', 'timestamps'])
ConvergenceInfo = namedtuple('ConvergenceInfo', [
    'jobs', 'best_fv', 'best_sv', 'best_job_id', 'spread', 'trend', 'n_jobs',
])

JobInfo.__doc__ = """Metadata for a single rigorous optimization job.

Attributes: id, iterations, best_fv, timestamp, n_entries, n_nonfinite, first_fv.

``n_entries`` is the number of callback entries of the job (equal to ``iterations``);
``n_nonfinite`` counts the entries rejected as non-finite (``fv`` is ``inf``/NaN or at least
``NONFINITE_FV``), a search that wastes many iterations that way or stalls looks otherwise
like a healthy one (#346).

``first_fv`` is the objective value at the start of the job (its first callback entry): ``best_fv < first_fv``
means the job improved on its start, and for a seeded job it is the value of the seed, which tells whether the
seed was used (#396). ``None`` when it cannot be read.
"""

# the objective returns this order of magnitude (or inf) for a rejected evaluation
NONFINITE_FV = 1e7


class NoCompletedJobError(FileNotFoundError):
    """No job with at least one real result exists (yet) in the analysis folder, e.g. right after launch.

    A ``FileNotFoundError``, so existing handlers keep working; catch this class to tell the
    "no result yet" case from other missing files.
    """

JobConvergence.__doc__ = """Per-job convergence detail with full fv trajectory.

Attributes: id, evals (list of eval counts), fvs (list of fv values),
best_fv, best_sv, timestamps (list of datetimes).
"""

ConvergenceInfo.__doc__ = """Summary of convergence across all jobs.

Attributes: jobs (list of JobConvergence), best_fv, best_sv, best_job_id,
spread, trend ('improving'/'worsening'/'stable'), n_jobs.
"""


def fv_to_sv(fv):
    """Convert objective function value (fv) to Score Value (SV, 0-100 scale).

    The raw optimizer objective fv is negative and nonlinear, making it hard
    to interpret. SV maps it to a human-readable 0-100 quality scale via:

        SV = -200 / (1 + exp(-1.5 * fv)) + 100

    Quality thresholds:
        SV >= 80 : Good (green in plot_convergence)
        SV 60-80 : Fair (orange)
        SV <  60 : Poor (red)

    Reference points:
        fv = -3  -> SV ~= 98
        fv = -1  -> SV ~= 64
        fv =  0  -> SV =   0

    Can also be applied to individual score values (not just the total fv)
    to identify which objectives are bottlenecks.

    **SV saturates.** The curve flattens at -100: fv = 3 gives SV = -97.8, fv = 5 gives -99.89, and
    every fv above about 7.5 (731 for a start with proportions ``[1, 1, 1, 1]`` on SAMPLE5) prints ``SV -100.00``.
    SV is informative for fv up to about 3; beyond it compare fv itself, and ask ``Score.explain()``
    which term dominates and whether the evaluation was valid (molass-library#407).

    Parameters
    ----------
    fv : float or array-like
        Objective function value(s).

    Returns
    -------
    float or ndarray
        Score Value(s) on 0-100 scale.
    """
    import numpy as np
    fv = np.asarray(fv, dtype=float)
    return -200.0 / (1.0 + np.exp(-1.5 * fv)) + 100.0

def _rigorous_method_label(optimizer_folder):
    """Describe how a rigorous result was made, e.g. 'rigorous optimization (BH)'.

    The solver name is read from ``recipe.json`` when present.
    """
    label = "rigorous optimization"
    try:
        import json
        with open(os.path.join(optimizer_folder, 'recipe.json')) as f:
            method = json.load(f).get('method')
        if method:
            label += f" ({method.upper()})"
    except Exception:
        pass
    return label

def construct_decomposition_from_results(run_info, **kwargs):
    """Construct a ``Decomposition`` from the current (live or on-disk) state
    of a rigorous optimization run. Called via ``run_info.get_current_decomposition()``.

    Intended for monitoring a *currently running* (or just-finished) in-process
    optimization: it reports the latest job's best parameters, which during an
    active run means "what the optimizer has found so far," not necessarily
    the best result across every job ever recorded in this folder. For "the
    single best completed result," including after a kernel restart or a
    GUI-exported "restore" notebook, use ``RunInfo.restore(decomp,
    analysis_folder).load_best()`` instead (see ``RunInfo.reconnect()``'s
    docstring) -- it selects the best-``fv`` job explicitly rather than the
    most recently created one.

    Prefers ``run_info.analysis_folder`` to locate the optimizer folder when
    available, falling back to the ``optimizer_folder`` legacy global setting
    only when it is not (molass-library#290) -- the global is set as a side
    effect of launching an in-process run in *this* kernel session, so it can
    be silently stale or unset for a ``run_info`` reconstructed via
    ``RunInfo.reconnect()``/``restore()`` in a fresh session.
    """
    if run_info.analysis_folder is not None:
        optimizer_folder = os.path.join(os.path.abspath(run_info.analysis_folder), "optimized")
    else:
        optimizer_folder = get_setting('optimizer_folder')
    wait_for_first_results = kwargs.get('wait_for_first_results', False)
    if wait_for_first_results:
        print(f"Waiting for first results in optimizer folder: {optimizer_folder}")
        import time
        while True:
            jobs_folder = os.path.join(optimizer_folder, "jobs")
            if os.path.exists(jobs_folder):
                jobids = [d for d in os.listdir(jobs_folder) if os.path.isdir(os.path.join(jobs_folder, d))]
                if len(jobids) > 0:
                    job_result_folder = os.path.join(optimizer_folder, "jobs", jobids[-1])
                    result_file = os.path.join(job_result_folder, "callback.txt")
                    if os.path.exists(result_file):
                        try:
                            params = get_params(job_result_folder)
                            break
                        except Exception:
                            pass
            time.sleep(1)
 
    debug = kwargs.get('debug', False)
    if debug:
        print(f"Loading current decomposition from optimizer folder: {optimizer_folder}")
    jobid = kwargs.get('jobid', None)
    if jobid is None:
        jobs_folder = os.path.join(optimizer_folder, "jobs")
        jobids = [d for d in os.listdir(jobs_folder) if os.path.isdir(os.path.join(jobs_folder, d))]
        jobids.sort()
        jobid = jobids[-1]
    
    job_result_folder = os.path.join(optimizer_folder, "jobs", jobid)
    if debug:
        print(f"Using job id: {jobid}, folder: {job_result_folder}")

    ssd = run_info.ssd
    xr_icurve = ssd.xr.get_icurve()
    if ssd.has_uv():
        uv_icurve = ssd.uv.get_icurve()
    else:
        uv_icurve = None

    params = get_params(job_result_folder)
    optimizer = run_info.optimizer
    separated_params = optimizer.split_params_simple(params)

    # xr_ccurves
    if debug:
        from importlib import reload
        import molass.Rigorous.ComponentUtils
        reload(molass.Rigorous.ComponentUtils)
    from .ComponentUtils import get_xr_ccurves
    xr_ccurves = get_xr_ccurves(optimizer, xr_icurve, separated_params)

    # mapping
    a, b = separated_params[3]
    mapping = Mapping(a, b)

    # uv_ccurves
    uv_params = separated_params[4]
    uv_ccurves = []
    if uv_icurve is None:
        x = xr_icurve.x
    else:
        x = uv_icurve.x
    # G0346/G0367 (EGH): uv_params[k] = absolute UV peak height H_uv.
    # G1100-G1500 (SDM/LKM/GRM/EDM, Phase 1c): uv_params[k] = UV/XR ratio.
    # UvComponentCurve.scale must always be the ratio, so convert for EGH.
    _func_code = optimizer.get_function_code()
    _egh_uv = _func_code in ('G0346', 'G0367')
    for xr_ccurve, scale in zip(xr_ccurves, uv_params):
        if _egh_uv:
            xr_h = xr_ccurve.get_scale_param()
            ratio = scale / xr_h if xr_h > 0 else scale
        else:
            ratio = scale
        uv_ccurves.append(UvComponentCurve(x, mapping, xr_ccurve, ratio))
    result = Decomposition(ssd, xr_icurve, xr_ccurves, uv_icurve, uv_ccurves, **kwargs)
    result.method_label = _rigorous_method_label(optimizer_folder)
    return result


def load_rigorous_result(decomp, analysis_folder, jobid=None, rgcurve=None, xr_ranks=None, debug=False):
    """Load a rigorous optimization result from disk without launching a subprocess.

    This is the static result viewer: it reads the saved parameter vector from
    a completed job's ``callback.txt`` and reconstructs the ``Decomposition``
    using a lightweight (``for_split_only``) optimizer that only knows how to
    split parameters.

    Parameters
    ----------
    decomp : Decomposition
        The initial (quick) decomposition that was used as the starting point
        for rigorous optimization.  Provides ``ssd``, ``num_components``,
        model type, and baseline information.
    analysis_folder : str
        Path to the analysis folder used during optimization (same value
        passed to ``optimize_rigorously(analysis_folder=...)``).  
    jobid : str, optional
        Specific job id to load (subfolder name under ``optimized/jobs/``).  
        If ``None``, loads the latest (last sorted) job; ``'best'`` loads the job with the lowest
        objective value and attaches ``fv`` / ``sv`` to the result (see
        :func:`load_best_rigorous_result`).
    rgcurve : RgCurve, optional
        Pre-computed Rg curve.  When provided, skips the expensive per-frame
        Guinier fitting that ``ssd.xr.compute_rgcurve()`` would perform.
    xr_ranks : list of int, optional
        Explicit per-component rank override for the returned result (see
        :meth:`Decomposition.update_xr_ranks`). When ``None`` (the default),
        falls back to ``decomp.xr_ranks`` if that was already set -- so a
        rank choice made earlier in the pipeline (quick/upgraded decomposition)
        carries through automatically without callers having to repeat it.
    debug : bool, optional
        If True, reload modules from disk.

    Returns
    -------
    Decomposition
        A new Decomposition built from the optimized parameters.

    Examples
    --------
    After re-running cells 1-4 to restore ``corrected``, ``decomp``,
    ``rgcurve``::

        from molass.Rigorous.CurrentStateUtils import load_rigorous_result

        result = load_rigorous_result(decomp, "temp_analysis_scaffolded")
        result.plot_components(rgcurve=rgcurve)
    """
    from molass_legacy._MOLASS.SerialSettings import set_setting

    analysis_folder = os.path.abspath(analysis_folder)
    optimizer_folder = os.path.join(analysis_folder, "optimized")
    jobs_folder = os.path.join(optimizer_folder, "jobs")

    # Set legacy settings so other code can find the folders
    set_setting('analysis_folder', analysis_folder)
    set_setting('optimizer_folder', optimizer_folder)

    # Resolve job id
    best_job = None
    if isinstance(jobid, str) and jobid == 'best':
        # the job with the lowest objective value (a later job can be worse than an earlier one)
        valid_jobs = list_rigorous_jobs(analysis_folder)
        if not valid_jobs:
            raise NoCompletedJobError(
                f"No completed job (with at least one real result) found in {jobs_folder}"
            )
        best_job = min(valid_jobs, key=lambda j: j.best_fv)
        jobid = best_job.id
    elif jobid is None:
        # Skip jobs that only have the single init-params entry (e.g. a round
        # still starting up, or one interrupted before its first real result) --
        # same guard as list_rigorous_jobs() (issue #188). Without this, "latest
        # job" can pick an in-progress/incomplete job and crash deep inside
        # get_params() with a cryptic IndexError instead of a clear message.
        valid_jobs = list_rigorous_jobs(analysis_folder)
        if not valid_jobs:
            raise NoCompletedJobError(
                f"No completed job (with at least one real result) found in {jobs_folder}"
            )
        jobid = valid_jobs[-1].id

    job_result_folder = os.path.join(jobs_folder, jobid)
    print(f"Loading rigorous result from job: {jobid}")

    # Load optimized parameters
    params = get_params(job_result_folder, debug=debug)

    # Build lightweight optimizer — for parameter splitting only, no heavy state
    if debug:
        from importlib import reload
        import molass.Rigorous.LegacyBridgeUtils
        reload(molass.Rigorous.LegacyBridgeUtils)
        import molass.Rigorous.FunctionCodeUtils
        reload(molass.Rigorous.FunctionCodeUtils)
    from molass.Rigorous.LegacyBridgeUtils import (
        make_dsets_from_decomposition,
        make_basecurves_from_decomposition,
        construct_legacy_optimizer,
    )

    ssd = decomp.ssd
    rgcurve_for_dsets = rgcurve if rgcurve is not None else ssd.xr.compute_rgcurve()
    from molass.Global.Quiet import quiet_legacy
    with quiet_legacy(debug):
        dsets = make_dsets_from_decomposition(decomp, rgcurve_for_dsets, debug=debug)
        basecurves, _ = make_basecurves_from_decomposition(decomp, debug=debug)
    spectral_vectors = ssd.get_spectral_vectors()
    model = decomp.xr_ccurves[0].model

    # Auto-select G1200 (SDM-Gamma) when applicable.  See issue #89.
    from .FunctionCodeUtils import detect_function_code
    function_code = detect_function_code(decomp)

    optimizer = construct_legacy_optimizer(
        dsets, basecurves, spectral_vectors,
        num_components=decomp.num_components,
        model=model,
        function_code=function_code,
        for_split_only=True,
    )

    # Split parameters → component arrays
    separated_params = optimizer.split_params_simple(params)

    # Reconstruct XR component curves
    if debug:
        from importlib import reload
        import molass.Rigorous.ComponentUtils
        reload(molass.Rigorous.ComponentUtils)
    from .ComponentUtils import get_xr_ccurves
    xr_icurve = ssd.xr.get_icurve()
    xr_ccurves = get_xr_ccurves(optimizer, xr_icurve, separated_params)

    # Mapping and UV component curves
    a, b = separated_params[3]
    mapping = Mapping(a, b)
    uv_params = separated_params[4]

    if ssd.has_uv():
        uv_icurve = ssd.uv.get_icurve()
        x = uv_icurve.x
    else:
        uv_icurve = None
        x = xr_icurve.x

    uv_ccurves = []
    # G0346/G0367 (EGH): uv_params[k] = absolute UV peak height H_uv.
    # G1100-G1500 (SDM/LKM/GRM/EDM, Phase 1c): uv_params[k] = UV/XR ratio.
    # UvComponentCurve.scale must always be the ratio, so convert for EGH.
    _func_code = optimizer.get_function_code()
    _egh_uv = _func_code in ('G0346', 'G0367')
    for xr_ccurve, scale in zip(xr_ccurves, uv_params):
        if _egh_uv:
            xr_h = xr_ccurve.get_scale_param()
            ratio = scale / xr_h if xr_h > 0 else scale
        else:
            ratio = scale
        uv_ccurves.append(UvComponentCurve(x, mapping, xr_ccurve, ratio))

    # Preserve the optimizer's Rg values so that
    # compute_reconstructed_rgcurve() matches MplMonitor.
    optimizer_rgs = np.asarray(separated_params[2], dtype=float)

    result = Decomposition(ssd, xr_icurve, xr_ccurves, uv_icurve, uv_ccurves,
                           optimizer_rgs=optimizer_rgs)
    result.method_label = _rigorous_method_label(optimizer_folder)
    result._rigorous_params = np.array(params, dtype=float)
    result._rigorous_basis = decomp
    ranks = xr_ranks if xr_ranks is not None else getattr(decomp, 'xr_ranks', None)
    if ranks is not None:
        result.update_xr_ranks(list(ranks))
    if best_job is not None:
        # same convention as RunInfo.load_best(): `result.fv` / `result.sv` without re-parsing callback.txt
        result.fv = best_job.best_fv
        result.sv = float(fv_to_sv(best_job.best_fv))
    return result


def load_best_rigorous_result(decomp, analysis_folder, rgcurve=None, xr_ranks=None, debug=False):
    """Load the best (lowest objective value) rigorous result from an analysis folder in one call.

    ``load_rigorous_result(..., jobid=None)`` loads the *latest* job, which can be worse than an
    earlier one (e.g. a reseeded round that has not improved yet); this picks the best job of
    ``list_rigorous_jobs()`` instead, and attaches ``fv`` and ``sv`` to the result as
    ``RunInfo.load_best()`` does (molass-library#336).

    Parameters
    ----------
    decomp, analysis_folder, rgcurve, xr_ranks, debug
        As in :func:`load_rigorous_result`.

    Returns
    -------
    Decomposition
        The result, with ``fv`` (best objective value) and ``sv`` (score value, 0-100) attributes.

    Raises
    ------
    FileNotFoundError
        If no completed job (with at least one real result) exists yet.
    """
    return load_rigorous_result(decomp, analysis_folder, jobid='best', rgcurve=rgcurve,
                                xr_ranks=xr_ranks, debug=debug)


def load_analysis_session(analysis_folder, jobid='best', debug=False, in_folder=None, progress_cb=None):
    """Reconstruct a full session from just an ``analysis_folder``.

    Replays the same SSD -> trim -> correct -> quick_decomposition -> upgrade
    pipeline used when the analysis_folder was first created (from its
    ``recipe.json``), then attaches the best rigorous-optimization result found
    on disk. Use this to resume a GUI/notebook session after a restart, without
    needing to remember or re-supply the original pipeline parameters.

    Parameters
    ----------
    analysis_folder : str
        Same value passed to ``optimize_rigorously(analysis_folder=...)``.
    jobid : str or None, optional
        Specific job id to load. The default ``'best'`` loads the job with the lowest
        objective value (a later job can be worse than an earlier one, #343); ``None``
        loads the latest valid job.
    debug : bool, optional
        If True, reload modules from disk.
    in_folder : str, optional
        Folder holding the input data, for an analysis folder whose recorded data path does not
        exist here (another machine, moved data); see ``rebuild_decomposition_from_recipe`` (#348).
    progress_cb : callable, optional
        ``progress_cb(stage, fraction)`` while the decomposition is rebuilt (#401).

    Returns
    -------
    ssd : SecSaxsData
        The raw loaded data.

    trimmed : SecSaxsData
        Trimmed (uncorrected) SSD -- pass as ``trimmed_ssd`` to a further
        ``optimize_rigorously()`` call to resume.
    decomp : Decomposition
        The initial (estimator) decomposition, not yet attached to any result.
    result : Decomposition
        The best rigorous-optimization result found on disk.
    recipe : dict
        The raw ``recipe.json`` contents (model, num_components, decomp_params, ...).

    Examples
    --------
    ::

        from molass.Rigorous.CurrentStateUtils import load_analysis_session
        ssd, trimmed, decomp, result, recipe = load_analysis_session(analysis_folder)
        result.plot_components()
    """
    if debug:
        from importlib import reload
        import molass.Rigorous.RecipeRunner
        reload(molass.Rigorous.RecipeRunner)
    from molass.Rigorous.RecipeRunner import rebuild_decomposition_from_recipe
    ssd, trimmed, decomp, recipe = rebuild_decomposition_from_recipe(analysis_folder, in_folder=in_folder,
                                                                     progress_cb=progress_cb)
    result = load_rigorous_result(decomp, analysis_folder, jobid=jobid, debug=debug)
    return ssd, trimmed, decomp, result, recipe


def list_rigorous_jobs(analysis_folder):
    """List completed rigorous optimization jobs on disk.

    Scans the ``analysis_folder/optimized/jobs/`` directory and returns
    metadata for each job that has a ``callback.txt`` file.

    Parameters
    ----------
    analysis_folder : str
        The same ``analysis_folder`` passed to ``optimize_rigorously()``.

    Returns
    -------
    list of JobInfo
        Each entry is a ``JobInfo(id, iterations, best_fv, timestamp, n_entries, n_nonfinite, first_fv)``
        namedtuple (``n_nonfinite``: entries rejected as non-finite, #346).  The list is sorted by job id.

    Examples
    --------
    ::

        jobs = decomp.list_rigorous_jobs("temp_analysis_scaffolded")
        for job in jobs:
            print(f"Job {job.id}: {job.iterations} iters, best fv={job.best_fv:.4f}")
    """
    import numpy as np
    from molass_legacy.Optimizer.StateSequence import read_callback_txt_impl

    analysis_folder = os.path.abspath(analysis_folder)
    jobs_folder = os.path.join(analysis_folder, "optimized", "jobs")

    if not os.path.exists(jobs_folder):
        return []

    result = []
    for d in sorted(os.listdir(jobs_folder)):
        job_dir = os.path.join(jobs_folder, d)
        if not os.path.isdir(job_dir):
            continue
        cb_file = os.path.join(job_dir, "callback.txt")
        if not os.path.exists(cb_file):
            continue

        stats = _read_job_stats(cb_file, read_callback_txt_impl)
        if stats is None:
            continue
        iterations, best_fv, timestamp, n_nonfinite, first_fv = stats
        result.append(JobInfo(id=d, iterations=iterations,
                              best_fv=best_fv, timestamp=timestamp,
                              n_entries=iterations, n_nonfinite=n_nonfinite, first_fv=first_fv))
    return result


# callback.txt of a running job is polled (the GUI calls live_status() twice a second), parse it only when it changed
_job_stats_cache = {}


def _read_job_stats(cb_file, read_callback_txt_impl):
    """``(iterations, best_fv, timestamp, n_nonfinite, first_fv)`` of a callback.txt, ``None`` if the job has no real result yet."""
    try:
        st = os.stat(cb_file)
        key = (st.st_mtime_ns, st.st_size)
    except OSError:
        key = None
    cached = _job_stats_cache.get(cb_file)
    if key is not None and cached is not None and cached[0] == key:
        return cached[1]

    fv_list, _ = read_callback_txt_impl(cb_file)
    # Guard against premature reads.  The very first callback.txt entry is
    # always the init-params evaluation written before any search begins:
    #   BH:  c=0, a=False  (init); subsequent entries have a=True when BH
    #        accepts a jump.
    #   NS:  a is ALWAYS False (hardcoded in SamplerCallback.__call__);
    #        the counter rises with each NS iteration callback.
    # Skip the job if only the single init entry exists (i.e. the search
    # has not yet made its first move in either method). (issue #188)
    if not fv_list or len(fv_list) <= 1:
        stats = None
    else:
        # Use all entries for best_fv regardless of a=True/False.
        # For BH: the true best may be in a rejected basin (a=False).
        # For CMA: a=True marks a generation improvement but NOT whether it
        #   beats the init params — init gets a=False and is often the best.
        # For NS: all entries are a=False by design.
        # get_params() (Scripting.py) also uses argmin over all entries.
        stats = (len(fv_list),
                 float(min(row[1] for row in fv_list)),
                 fv_list[-1][3],      # timestamp of the last iteration
                 sum(1 for row in fv_list if not _is_finite_fv(row[1])),
                 float(fv_list[0][1]))   # the start of the job (#396)
    if key is not None:
        _job_stats_cache[cb_file] = (key, stats)
        _job_times_cache[cb_file] = [row[3] for row in fv_list[-_RATE_TIMES:] if row[3] is not None]
    return stats


# the last timestamps of each callback.txt, from the same parse as the stats above (for seconds_per_callback)
_RATE_TIMES = 51
_job_times_cache = {}

# number of recent callback intervals the mean of seconds_per_callback() is taken over
RATE_WINDOW = 10


def seconds_per_callback(analysis_folder, recent=RATE_WINDOW):
    """Recent mean time between two callbacks of the running (or last) job, in seconds (#397).

    The mean over the last ``recent`` intervals of the newest job that has at least two callback entries,
    from the timestamps in its ``callback.txt`` (one second resolution). ``None`` when there are fewer
    than two timestamps. It shows the rate of a search: an iteration that takes 3 minutes where an
    earlier run of the same data needed 11 seconds looks like a healthy run otherwise.

    Note that a callback is an accepted step of the solver, not an objective evaluation: for BH it is one
    hop, for DE a new best, so the rates of different methods are not comparable.
    """
    recent = max(1, min(int(recent), _RATE_TIMES - 1))
    for job in reversed(list_rigorous_jobs(analysis_folder)):
        cb_file = os.path.join(os.path.abspath(analysis_folder), "optimized", "jobs", job.id, "callback.txt")
        times = _job_times_cache.get(cb_file, [])[-(recent + 1):]
        if len(times) >= 2:
            return (times[-1] - times[0]).total_seconds() / (len(times) - 1)
    return None


def _is_finite_fv(fv):
    return bool(np.isfinite(fv)) and abs(fv) < NONFINITE_FV


def count_stalled_jobs(jobs, tol=1e-3):
    """Number of trailing jobs that did not improve the best objective value so far (#346).

    ``jobs`` is a list of :class:`JobInfo` in job order (as ``list_rigorous_jobs`` returns it).
    For best values -1.511, -1.574, -1.574, -1.574 the answer is 2: the last two jobs did not
    improve on the first one that reached -1.574. Improvements smaller than ``tol`` (an
    objective value of about -1.5 changing in the fourth digit) do not count.
    """
    best = None
    stalled = 0
    for job in jobs:
        fv = job.best_fv
        if best is None or fv < best - tol:
            best = fv
            stalled = 0
        else:
            stalled += 1
    return stalled


def has_rigorous_results(analysis_folder):
    """Check whether any rigorous optimization results are available.

    This is a lightweight filesystem check — it does not parse results.
    Use this to poll readiness before calling ``load_rigorous_result()``
    or ``list_rigorous_jobs()``.

    Parameters
    ----------
    analysis_folder : str
        The same ``analysis_folder`` passed to ``optimize_rigorously()``.

    Returns
    -------
    bool
        ``True`` if at least one job has written a ``callback.txt`` file.

    Examples
    --------
    ::

        if decomp.has_rigorous_results("temp_analysis"):
            result = decomp.load_rigorous_result("temp_analysis")
    """
    analysis_folder = os.path.abspath(analysis_folder)
    jobs_folder = os.path.join(analysis_folder, "optimized", "jobs")

    if not os.path.isdir(jobs_folder):
        return False

    for d in os.listdir(jobs_folder):
        job_dir = os.path.join(jobs_folder, d)
        if os.path.isdir(job_dir) and os.path.exists(os.path.join(job_dir, "callback.txt")):
            return True

    return False


def wait_for_rigorous_results(analysis_folder, timeout=600, poll_interval=5):
    """Block until rigorous optimization results become available.

    Polls the filesystem at regular intervals until at least one job
    has a parseable ``callback.txt`` file, or the timeout is reached.

    Note: this checks ``list_rigorous_jobs()`` (not just file existence)
    to avoid a race condition where the file is created but not yet written.

    Parameters
    ----------
    analysis_folder : str
        The same ``analysis_folder`` passed to ``optimize_rigorously()``.
    timeout : float, optional
        Maximum seconds to wait (default 600 = 10 minutes).
        Use ``0`` or ``None`` for no timeout.
    poll_interval : float, optional
        Seconds between filesystem checks (default 5).

    Returns
    -------
    bool
        ``True`` if results appeared before timeout, ``False`` if timed out.

    Examples
    --------
    ::

        decomp.optimize_rigorously(analysis_folder="temp", ...)
        if Decomposition.wait_for_rigorous_results("temp"):
            result = decomp.load_rigorous_result("temp")
        else:
            print("Timed out waiting for results.")
    """
    import time

    elapsed = 0.0
    while not list_rigorous_jobs(analysis_folder):
        if timeout and elapsed >= timeout:
            return False
        time.sleep(poll_interval)
        elapsed += poll_interval

    return True


def parse_sv_history(analysis_folder):
    """Parse all ``callback.txt`` files and return the SV best-so-far trajectory.

    This is the pure data-extraction layer shared by :func:`check_progress`
    and :attr:`RunInfo.sv_history`.  No printing, no file writes.

    Parameters
    ----------
    analysis_folder : str
        Root folder for optimizer output (contains ``optimized/jobs/``).

    Returns
    -------
    list of float
        ``sv_best_so_far``: one SV value per accepted evaluation, accumulated
        as the running minimum.  Empty list if no evaluations are recorded yet.
    """
    import os, re
    import numpy as np

    jobs_folder = os.path.join(os.path.abspath(analysis_folder), "optimized", "jobs")
    if not os.path.isdir(jobs_folder):
        return []

    all_fvals = []
    for jobid in sorted(os.listdir(jobs_folder)):
        cb = os.path.join(jobs_folder, jobid, "callback.txt")
        if not os.path.exists(cb):
            continue
        content = open(cb, encoding="utf-8", errors="replace").read()
        fvals = [float(m) for m in re.findall(r"^f=([\-\d.eE+]+)", content, re.MULTILINE)]
        all_fvals.extend(fvals)

    if not all_fvals:
        return []

    best_so_far = np.minimum.accumulate(all_fvals)
    sv_so_far = -200 / (1 + np.exp(-1.5 * best_so_far)) + 100
    return [float(v) for v in sv_so_far]


def parse_sv_history_raw(analysis_folder):
    """Parse all ``callback.txt`` files and return the raw per-evaluation SV trajectory.

    Unlike :func:`parse_sv_history`, no running minimum is applied -- each
    entry is the actual SV of that individual trial, including rejected
    (``a=False``) ones.  This is what makes BH's flat "best so far" line look
    monotonous: most trials are rejected and never move the accumulated
    value, even though the optimizer is actively exploring between jumps.

    Parameters
    ----------
    analysis_folder : str
        Root folder for optimizer output (contains ``optimized/jobs/``).

    Returns
    -------
    list of float
        One SV value per evaluation, in trial order, not accumulated.
        Same length and order as :func:`parse_sv_history`'s output for the
        same folder.  Empty list if no evaluations are recorded yet.
    """
    import os, re, math

    jobs_folder = os.path.join(os.path.abspath(analysis_folder), "optimized", "jobs")
    if not os.path.isdir(jobs_folder):
        return []

    all_fvals = []
    for jobid in sorted(os.listdir(jobs_folder)):
        cb = os.path.join(jobs_folder, jobid, "callback.txt")
        if not os.path.exists(cb):
            continue
        content = open(cb, encoding="utf-8", errors="replace").read()
        fvals = [float(m) for m in re.findall(r"^f=([\-\d.eE+]+)", content, re.MULTILINE)]
        all_fvals.extend(fvals)

    return [-200 / (1 + math.exp(-1.5 * fv)) + 100 for fv in all_fvals]


def parse_rg_history(analysis_folder, optimizer):
    """Parse all ``callback.txt`` files and return per-component Rg trajectories.

    Rg is a free parameter in the rigorous optimizer's parametrization (one
    column per component in the raw ``x=`` vector), not something re-derived
    from Guinier analysis after the fact -- see ``params_type.get_rg_start_index()``
    in molass-legacy (``EghParams``, ``SdmParams``, etc.), the same mechanism the
    legacy PeakEditor dashboard's "Rg Values" panel already relies on.

    Parameters
    ----------
    analysis_folder : str
        Root folder for optimizer output (contains ``optimized/jobs/``).
    optimizer : BasicOptimizer
        Needed for ``params_type.get_rg_start_index()`` and ``n_components`` --
        unlike :func:`parse_sv_history`, Rg column positions are model-specific
        and can't be derived from the callback file alone.

    Returns
    -------
    list of list of float
        One trajectory per component, each the same length/order as
        :func:`parse_sv_history_raw`'s output for the same folder (one entry
        per evaluation -- Rg has no "best so far" concept to accumulate).
        Empty list if no evaluations are recorded yet.
    """
    import os
    from molass_legacy.Optimizer.StateSequence import read_callback_txt_impl

    jobs_folder = os.path.join(os.path.abspath(analysis_folder), "optimized", "jobs")
    if not os.path.isdir(jobs_folder):
        return []

    rg_start = optimizer.params_type.get_rg_start_index()
    # optimizer.n_components = num_components + 1 (legacy convention: includes
    # a baseline pseudo-component); every params_type's rg block has exactly
    # n_components - 1 real per-component entries (see e.g. EghParams/SdmParams/
    # EdmParams.get_parameter_names -- nc = n_components - 1).
    n = optimizer.n_components - 1
    columns = [[] for _ in range(n)]

    for jobid in sorted(os.listdir(jobs_folder)):
        cb = os.path.join(jobs_folder, jobid, "callback.txt")
        if not os.path.exists(cb):
            continue
        _, x_list = read_callback_txt_impl(cb)
        for x in x_list:
            for k in range(n):
                columns[k].append(float(x[rg_start + k]))

    if not columns[0]:
        return []
    return columns


def try_fast_rg_curve(decomp, analysis_folder, debug=False):
    """Cache ``decomp``'s Rg curve from a previous run's ``rg-curve/`` export.

    ``Decomposition.get_rg_curve()`` runs one Guinier fit per elution frame --
    the heaviest step when restoring a completed rigorous-optimization result
    (Open Existing Analysis / a restored notebook). But that same per-frame
    Rg curve was already computed and exported to ``analysis_folder/optimized/
    rg-curve/`` the first time this analysis ran (see
    ``LegacyBridgeUtils.prepare_rigorous_folders``), and the legacy subprocess
    already reloads it from there (``RgCurveProxy``, ~0.01s) instead of
    recomputing on every job. This does the same reload for library callers:
    on success, ``decomp._rgcurve`` is populated so both ``decomp.get_rg_curve()``
    and ``decomp.score()`` (which calls it internally) pick up the cached value
    for free -- no code at the call site needs to change.

    Parameters
    ----------
    decomp : Decomposition
        The (freshly rebuilt, not-yet-scored) decomposition to cache onto --
        typically the ``decomp`` returned by ``rebuild_decomposition_from_recipe``.
    analysis_folder : str
        Same value passed to ``optimize_rigorously(analysis_folder=...)``.
    debug : bool, optional
        If True, show the output the legacy code prints (discarded by default).

    Returns
    -------
    bool
        True if the cached curve was found and loaded (fast path taken).
        False if no usable export was found -- callers should fall back to
        ``decomp.get_rg_curve()`` (the slow, always-correct path).

    Examples
    --------
    ::

        ssd, trimmed, decomp, recipe = rebuild_decomposition_from_recipe(analysis_folder)
        if not try_fast_rg_curve(decomp, analysis_folder):
            decomp.get_rg_curve()  # fall back to the full per-frame Guinier fit
        score = decomp.score(trimmed_ssd=trimmed)  # picks up the cached curve either way
    """
    from molass.Global.Quiet import quiet_legacy
    try:
        with quiet_legacy(debug):
            from molass_legacy.RgProcess.RgCurve import check_rg_folder
            from molass_legacy.RgProcess.RgCurveProxy import RgCurveProxy
            from molass.Rigorous.LegacyBridgeUtils import _make_elcurve
            from molass.Guinier.RgCurveUtils import get_connected_curve_info
            from molass.Guinier.RgCurve import RgCurve

            rg_curve_folder = os.path.join(os.path.abspath(analysis_folder), "optimized", "rg-curve")
            if not check_rg_folder(rg_curve_folder):
                return False

            xr_curve = _make_elcurve(*decomp.ssd.xr.get_icurve().get_xy())
            proxy = RgCurveProxy(xr_curve, rg_curve_folder)
            indeces, _, rgvalues, scores, _ = get_connected_curve_info(proxy)
            decomp._rgcurve = RgCurve(indeces, rgvalues, scores)
            return True
    except Exception:
        return False


def parse_sv_history_per_job(analysis_folder):
    """Parse ``callback.txt`` files and return per-job SV best-so-far trajectories.

    Like :func:`parse_sv_history` but preserves job boundaries.  Each job's
    SV sequence starts fresh from its own first accepted evaluation but
    inherits the global running minimum from all preceding jobs.

    Parameters
    ----------
    analysis_folder : str
        Root folder for optimizer output (contains ``optimized/jobs/``).

    Returns
    -------
    dict[str, list of float]
        Mapping from job id (e.g. ``'000'``, ``'001'``) to the list of
        global best-SV-so-far values recorded within that job.  Jobs with no
        accepted evaluations are omitted.  Empty dict if no evaluations are
        recorded yet.

    Examples
    --------
    ::

        per_job = parse_sv_history_per_job(run_info.analysis_folder)
        for job_id, svs in per_job.items():
            print(f"job {job_id}: {len(svs)} evals, best SV = {svs[-1]:.1f}")
    """
    import os, re
    import numpy as np

    jobs_folder = os.path.join(os.path.abspath(analysis_folder), "optimized", "jobs")
    if not os.path.isdir(jobs_folder):
        return {}

    result = {}
    global_best_fv = None

    for jobid in sorted(os.listdir(jobs_folder)):
        cb = os.path.join(jobs_folder, jobid, "callback.txt")
        if not os.path.exists(cb):
            continue
        content = open(cb, encoding="utf-8", errors="replace").read()
        fvals = [float(m) for m in re.findall(r"^f=([\-\d.eE+]+)", content, re.MULTILINE)]
        if not fvals:
            continue

        job_svs = []
        for fv in fvals:
            if global_best_fv is None or fv < global_best_fv:
                global_best_fv = fv
            sv = -200 / (1 + np.exp(-1.5 * global_best_fv)) + 100
            job_svs.append(float(sv))
        result[jobid] = job_svs

    return result


def check_progress(run_info_or_folder, label=None, write_snapshot=False):
    """Read callback.txt(s) from all jobs and report best SV so far.

    Re-runnable at any time while the optimizer is running or after it
    completes.  Accepts either a ``RunInfo`` object or a plain folder path
    string, so it works even when the caller holds an older ``RunInfo``
    instance from a previous session.

    Parameters
    ----------
    run_info_or_folder : RunInfo or str
        A ``RunInfo`` object (uses its ``analysis_folder`` attribute) or
        a plain ``analysis_folder`` path string.
    label : str, optional
        Display label prefix. Defaults to the basename of the analysis folder.
    write_snapshot : bool, optional
        If ``True``, write a compact JSON file to
        ``<analysis_folder>/optimized/progress_snapshot.json`` in addition to
        printing.  The file can be read back later — even from a new AI session
        — via :meth:`RunInfo.load_progress_snapshot` or ``json.load(open(...))``::

            _run_sub.check_progress(write_snapshot=True)
            snap = _run_sub.load_progress_snapshot()  # dict

        Default ``False`` (print-only, no side effects).

    Returns
    -------
    dict or None
        Progress data dict when there are evaluations to report; ``None``
        otherwise.  Keys: ``label``, ``n_callbacks``, ``best_fv``, ``best_sv``,
        ``sv_best_so_far`` (full list), ``timestamp`` (ISO 8601 UTC).

    Examples
    --------
    ::

        # Via the RunInfo method (requires current class):
        _run_sub.check_progress(label="subprocess")

        # Persist for later AI-session retrieval:
        snap = _run_sub.check_progress(write_snapshot=True)

        # Via the standalone function (works with any RunInfo or a folder path):
        from molass.Rigorous import check_progress
        check_progress(_run_sub, label="subprocess")
        check_progress("/path/to/analysis_folder")  # plain string also accepted
    """
    import os
    import numpy as np

    # Accept RunInfo instance or plain string
    if isinstance(run_info_or_folder, str):
        analysis_folder = run_info_or_folder
    else:
        analysis_folder = getattr(run_info_or_folder, 'analysis_folder', None)
        if analysis_folder is None:
            print("check_progress: no analysis_folder set on this RunInfo")
            return

    if label is None:
        label = os.path.basename(analysis_folder.rstrip("/\\"))

    jobs_folder = os.path.join(os.path.abspath(analysis_folder), "optimized", "jobs")
    if not os.path.isdir(jobs_folder):
        print(f"{label}: jobs folder not yet created at:\n  {jobs_folder}")
        return

    sv_so_far = parse_sv_history(analysis_folder)
    if not sv_so_far:
        print(f"{label}: no f= lines yet in {jobs_folder}")
        return

    best_sv = sv_so_far[-1]  # last value of min-so-far = global best
    # Invert SV = -200/(1+exp(-1.5*fv))+100  →  fv = -ln(200/(100-SV)-1)/1.5
    best_fv = -np.log(200.0 / (100.0 - best_sv) - 1.0) / 1.5

    print(f"{label}: {len(sv_so_far)} evaluations")
    print(f"  best fv = {best_fv:.4f}  \u2192  SV = {best_sv:.2f}")
    print(f"  SV best-so-far (last 10): {[round(v, 2) for v in sv_so_far[-10:]]}")

    from datetime import datetime, timezone
    snapshot = {
        "label": label,
        "n_callbacks": len(sv_so_far),
        "n_evals": len(sv_so_far),  # deprecated alias (#231)
        "num_evals": len(sv_so_far),  # legacy key kept for existing snapshots
        "best_fv": float(best_fv),
        "best_sv": float(best_sv),
        "sv_best_so_far": sv_so_far,
        "timestamp": datetime.now(timezone.utc).isoformat(),
    }

    if write_snapshot:
        import json
        snapshot_path = os.path.join(
            os.path.abspath(analysis_folder), "optimized", "progress_snapshot.json"
        )
        with open(snapshot_path, "w", encoding="utf-8") as fh:
            json.dump(snapshot, fh, indent=2)
        print(f"  snapshot written → {snapshot_path}")

    return snapshot


def read_convergence_data(analysis_folder):
    """Read convergence data from all completed rigorous optimization jobs.

    Parameters
    ----------
    analysis_folder : str
        The same ``analysis_folder`` passed to ``optimize_rigorously()``.

    Returns
    -------
    ConvergenceInfo
        Summary with per-job trajectories and cross-job diagnostics.
        Key fields for programmatic assessment:

        - ``best_fv`` — global best objective value
        - ``spread`` — difference between worst and best job's best_fv
        - ``trend`` — ``'improving'``, ``'worsening'``, or ``'stable'``
        - ``jobs`` — list of ``JobConvergence`` with full fv trajectories

    Examples
    --------
    ::

        info = Decomposition.plot_convergence("temp_analysis")
        print(f"Best fv: {info.best_fv:.4f}, spread: {info.spread:.6f}")
        print(f"Trend: {info.trend}")
    """
    import numpy as np
    from molass_legacy.Optimizer.StateSequence import read_callback_txt_impl

    analysis_folder = os.path.abspath(analysis_folder)
    jobs_folder = os.path.join(analysis_folder, "optimized", "jobs")

    if not os.path.exists(jobs_folder):
        raise FileNotFoundError(f"No jobs folder found at {jobs_folder}")

    job_convergences = []
    for d in sorted(os.listdir(jobs_folder)):
        job_dir = os.path.join(jobs_folder, d)
        if not os.path.isdir(job_dir):
            continue
        cb_file = os.path.join(job_dir, "callback.txt")
        if not os.path.exists(cb_file):
            continue

        fv_list, _ = read_callback_txt_impl(cb_file)
        if not fv_list:
            continue

        evals = [row[0] for row in fv_list]
        fvs = [row[1] for row in fv_list]
        timestamps = [row[3] for row in fv_list]
        best_fv = min(fvs)

        job_convergences.append(JobConvergence(
            id=d, evals=evals, fvs=fvs, best_fv=best_fv,
            best_sv=float(fv_to_sv(best_fv)), timestamps=timestamps,
        ))

    if not job_convergences:
        raise FileNotFoundError(f"No completed jobs found in {jobs_folder}")

    best_fvs = [j.best_fv for j in job_convergences]
    global_best = min(best_fvs)
    best_job_id = job_convergences[np.argmin(best_fvs)].id
    spread = max(best_fvs) - min(best_fvs)

    # Trend: compare first half vs second half averages
    n = len(best_fvs)
    if n < 2:
        trend = 'stable'
    else:
        first_half = np.mean(best_fvs[:n // 2])
        second_half = np.mean(best_fvs[n // 2:])
        if second_half < first_half - 1e-6:
            trend = 'improving'
        elif second_half > first_half + 1e-6:
            trend = 'worsening'
        else:
            trend = 'stable'

    return ConvergenceInfo(
        jobs=job_convergences,
        best_fv=global_best,
        best_sv=float(fv_to_sv(global_best)),
        best_job_id=best_job_id,
        spread=spread,
        trend=trend,
        n_jobs=len(job_convergences),
    )


def plot_convergence(analysis_folder, ax=None, title=None):
    """Plot convergence across rigorous optimization jobs.

    Left subplot: best fv per job (cross-job trend).
    Right subplot: fv trajectory within each job (overlaid).

    Parameters
    ----------
    analysis_folder : str
        The same ``analysis_folder`` passed to ``optimize_rigorously()``.
    ax : matplotlib Axes or array of Axes, optional
        If provided, plot into these axes (expects 2 axes).
        If ``None``, creates a new figure with 2 subplots.
    title : str, optional
        Figure title. If ``None``, uses a default.

    Returns
    -------
    ConvergenceInfo
        The convergence data (same as ``read_convergence_data()``),
        so the caller can inspect values programmatically.

    Examples
    --------
    ::

        info = Decomposition.plot_convergence("temp_analysis")
        print(f"Best: {info.best_fv:.4f}, trend: {info.trend}")
    """
    import matplotlib
    import matplotlib.pyplot as plt
    import numpy as np

    info = read_convergence_data(analysis_folder)

    if ax is None:
        fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    else:
        axes = np.asarray(ax).ravel()
        fig = axes[0].figure

    ax1, ax2 = axes[0], axes[1]

    # Left: best SV per job
    job_ids = [j.id for j in info.jobs]
    best_svs = [j.best_sv for j in info.jobs]
    x_pos = range(len(job_ids))
    colors = ['forestgreen' if sv >= 80 else 'steelblue' if sv >= 60 else 'salmon'
              for sv in best_svs]
    ax1.bar(x_pos, best_svs, color=colors, alpha=0.8)
    best_idx = np.argmax(best_svs)
    ax1.bar(best_idx, best_svs[best_idx], color='orange', alpha=0.9)
    ax1.set_xticks(x_pos)
    ax1.set_xticklabels(job_ids, rotation=45, fontsize=8)
    ax1.set_xlabel('Job')
    ax1.set_ylabel('SV (Score Value)')
    # Zoom y-axis to data range so small differences are visible
    sv_min, sv_max = min(best_svs), max(best_svs)
    sv_range = sv_max - sv_min if sv_max != sv_min else max(abs(sv_min), 1) * 0.01
    pad = sv_range * 0.3
    ax1.set_ylim(sv_min - pad, sv_max + pad)
    # Reference line at SV=80
    if sv_min - pad <= 80 <= sv_max + pad:
        ax1.axhline(80, color='green', linestyle='--', alpha=0.5, linewidth=1)
        ax1.text(len(job_ids) - 0.5, 80.5, 'good', fontsize=7, color='green', alpha=0.7)
    sv_spread = sv_max - sv_min
    ax1.set_title(f'Best SV per job (spread={sv_spread:.2f}, {info.trend})')

    # Right: SV trajectory — skip initial transient, zoom to converged region
    cmap = plt.cm.viridis
    n = len(info.jobs)
    all_final_svs = []
    for job in info.jobs:
        running_min_fv = np.minimum.accumulate(job.fvs)
        running_sv = fv_to_sv(running_min_fv)
        n_pts = len(running_sv)
        start = max(1, n_pts // 5)
        all_final_svs.extend(running_sv[start:].tolist())
    conv_min = min(all_final_svs) if all_final_svs else 0
    conv_max = max(all_final_svs) if all_final_svs else 100
    conv_range = conv_max - conv_min if conv_max != conv_min else max(abs(conv_min), 1) * 0.01
    for i, job in enumerate(info.jobs):
        color = cmap(i / max(n - 1, 1))
        running_min_fv = np.minimum.accumulate(job.fvs)
        running_sv = fv_to_sv(running_min_fv)
        ax2.plot(range(len(running_sv)), running_sv,
                 color=color, alpha=0.7, linewidth=1, label=job.id)
    # Zoom y-axis to converged region with padding
    y_pad = conv_range * 0.3
    ax2.set_ylim(conv_min - y_pad, conv_max + y_pad)
    # Reference line at SV=80 if in range
    if conv_min - y_pad <= 80 <= conv_max + y_pad:
        ax2.axhline(80, color='green', linestyle='--', alpha=0.5, linewidth=1)
    ax2.set_xlabel('Iteration')
    ax2.set_ylabel('Running best SV')
    ax2.set_title('Per-job convergence (zoomed)')
    if n <= 15:
        ax2.legend(fontsize=7, ncol=2, loc='upper right')

    if title is None:
        title = f'Convergence: {info.n_jobs} jobs, best SV={info.best_sv:.1f}'
    fig.suptitle(title, fontsize=13)
    fig.tight_layout()

    # Show the figure: use IPython display in notebooks, plt.show() elsewhere
    def _in_notebook():
        try:
            from IPython import get_ipython
            shell = get_ipython()
            return shell is not None and 'IPKernelApp' in shell.config
        except Exception:
            return False

    if _in_notebook():
        from IPython.display import display
        display(fig)
        plt.close(fig)
    else:
        from molass.Testing import is_interactive
        if is_interactive():
            plt.show()

    # Print summary for programmatic assessment
    quality = 'GOOD' if info.best_sv >= 80 else 'fair' if info.best_sv >= 60 else 'poor'
    print(f"Jobs: {info.n_jobs} | Best SV: {info.best_sv:.1f} ({quality}) | fv: {info.best_fv:.6f} (job {info.best_job_id})")
    sv_spread = max(j.best_sv for j in info.jobs) - min(j.best_sv for j in info.jobs)
    print(f"SV spread: {sv_spread:.2f} | Trend: {info.trend}")
    for j in info.jobs:
        print(f"  {j.id}: {len(j.fvs)} iters, SV={j.best_sv:.1f}, fv={j.best_fv:.6f}")

    return info