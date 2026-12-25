"""
Rigorous.RigorousImplement

Subprocess Coordinate Contract (Issue #80)
==========================================
When ``optimize_rigorously()`` exports data for the legacy subprocess
(``needs_export=True``, e.g. anomaly-masked datasets), the following
contract applies:

1. Exported filenames carry original frame numbers from ``ssd.xr.jv``
   (e.g. ``PREFIX_00032.dat``), so the legacy loader sets
   ``start_file_no`` correctly.
2. The restrict-lists written to ``trimming.txt`` are identity
   ``(0, N, N)`` — no re-trimming, since the data is already trimmed.
3. The subprocess does NOT need ``elution_recognition``, anomaly masks,
   or original trimming info — all preprocessing is already applied.
"""
import contextlib
import os
import numpy as np
from importlib import reload


def _debug_print(msg):
    """Print *msg* straight to the real stderr, bypassing this module's own
    stdout/stderr suppression.

    ``make_rigorous_decomposition_impl()``'s ``with _stack:`` block redirects
    ``sys.stdout``/``sys.stderr`` to an ``io.StringIO()`` whenever ``debug`` is
    falsy (the default) -- any ``print(..., flush=True)`` placed inside that
    block, or in code it calls (``prepare_rigorous_folders``, ``BackRunner``,
    etc.), is silently swallowed: no error, no output, easy to mistake for
    "execution stopped here" when it didn't. Use this helper instead of
    ``print()`` for any temporary diagnostic in or downstream of that scope.
    """
    import sys
    print(msg, file=sys.__stderr__, flush=True)


def _has_ipython_display():
    """Return True when running inside a Jupyter/IPython kernel (has ipywidgets
    display support), False in a plain script or terminal.

    Used to gracefully degrade ``monitor=True`` instead of crashing when the
    MplMonitor dashboard's ipywidgets/matplotlib calls run outside a notebook.
    """
    try:
        from IPython import get_ipython
        return get_ipython() is not None
    except Exception:
        return False


# Interactive GUI backends whose widgets may only be touched from the thread
# that created them -- MplMonitor's background watcher thread draws into
# whatever backend is active, which crashes the process (e.g. Tcl_AsyncDelete
# for TkAgg) instead of raising a catchable exception.
_GUI_BACKENDS = {'tkagg', 'qtagg', 'qt5agg', 'qt4agg', 'wxagg', 'gtk3agg', 'gtk4agg', 'macosx'}


def _is_interactive_gui_backend():
    """Return True when matplotlib's active backend is a main-thread-only GUI
    toolkit (Tk/Qt/Wx/GTK/macOS), False for inline/agg/widget backends.

    A real Jupyter/IPython kernel (``_has_ipython_display()`` True) can still
    end up with a GUI backend active -- e.g. ``%matplotlib inline`` was never
    run, or the kernel's default wasn't overridden -- so this check is needed
    in addition to, not instead of, ``_has_ipython_display()``.
    """
    try:
        import matplotlib
        return matplotlib.get_backend().lower() in _GUI_BACKENDS
    except Exception:
        return False


def _set_identity_restrict_lists(ssd):
    """Set identity (full-range) restrict_lists for already-exported data.

    When the SSD has been exported to temp_in_folder, the subprocess loads
    the already-trimmed data.  The restrict_lists must reference the exported
    data dimensions (identity slices), not the original raw dimensions.
    """
    from molass_legacy._MOLASS.SerialSettings import set_setting
    from molass_legacy.Trimming.TrimmingInfo import TrimmingInfo as LegacyTrimmingInfo

    xr = ssd.xr
    uv = ssd.uv

    if xr is not None:
        n_frames = xr.M.shape[1]   # number of exported XR frames
        n_q = xr.M.shape[0]        # number of exported q-values
        xr_restrict = [
            LegacyTrimmingInfo(1, 0, n_frames, n_frames),
            LegacyTrimmingInfo(1, 0, n_q, n_q),
        ]
    else:
        xr_restrict = None

    if uv is not None:
        n_uv_frames = uv.M.shape[1]
        n_wl = uv.M.shape[0]
        uv_restrict = [
            LegacyTrimmingInfo(1, 0, n_uv_frames, n_uv_frames),
            LegacyTrimmingInfo(1, 0, n_wl, n_wl),
        ]
    else:
        uv_restrict = None

    set_setting('xr_restrict_list', xr_restrict)
    set_setting('uv_restrict_list', uv_restrict)

def _apply_anomaly_interpolation(uncorrected_ssd, corrected_ssd=None):
    """Return a copy of *uncorrected_ssd* with anomalous frames interpolated.

    When the SSD has an anomaly mask (e.g. negative-peak region from ATP
    absorption), the excluded columns of the data matrix are replaced with
    per-row linear interpolation — the same smooth bridging that
    ``corrected_copy()`` applies after baseline subtraction.

    If no anomaly mask is present, the original SSD is returned unchanged
    (no copy is made).

    Parameters
    ----------
    uncorrected_ssd : SecSaxsData
        Trimmed but not baseline-corrected SSD to interpolate.
    corrected_ssd : SecSaxsData, optional
        Baseline-corrected SSD whose cached ``xr.anomaly_mask`` (a concrete
        boolean array set by ``corrected_copy()``) is used to determine which
        frames to exclude.  Falls back to ``uncorrected_ssd.xr`` if not given.
    """
    from molass.DataObjects.SecSaxsData import SecSaxsData

    # Prefer the corrected SSD for mask resolution: corrected_copy() caches
    # the resolved mask (concrete boolean array) from pre-correction auto-detect.
    # This avoids re-running auto-detection here.
    mask_source = corrected_ssd.xr if corrected_ssd is not None else uncorrected_ssd.xr
    exclude = SecSaxsData._resolve_neg_peak_exclude(mask_source)
    if exclude is None or not exclude.any():
        return uncorrected_ssd

    # Work on a copy so the caller's SSD is not modified
    ssd = uncorrected_ssd.copy(
        trimmed=uncorrected_ssd.trimmed,
        trimming=uncorrected_ssd.trimming,
        datafiles=getattr(uncorrected_ssd, 'datafiles', None),
    )
    SecSaxsData._interpolate_excluded(ssd.xr.M, exclude)

    # Interpolate UV frames corresponding to the XR anomaly region
    if ssd.uv is not None:
        mapping = uncorrected_ssd.get_mapping()
        if mapping is not None and not isinstance(mapping, tuple):
            xr_frames_excluded = ssd.xr.jv[exclude]
            uv_frames_mapped = mapping.slope * xr_frames_excluded + mapping.intercept
            uv_lo, uv_hi = uv_frames_mapped.min(), uv_frames_mapped.max()
            uv_exclude = (ssd.uv.jv >= uv_lo) & (ssd.uv.jv <= uv_hi)
            if uv_exclude.any():
                SecSaxsData._interpolate_excluded(ssd.uv.M, uv_exclude)

    return ssd

def find_global_best_params(jobs_dir, init_params=None):
    """Scan every completed job's ``callback.txt`` under *jobs_dir* and return
    the global-best params found across the entire job history.

    Single source of truth for "reseed from the best point found so far",
    shared by :func:`_load_best_init_params` (this module's ``clear_jobs=False``
    resume path) and ``MplMonitor``'s ``max_trials`` auto-resume / "Resume Job"
    button (molass-legacy) -- before this helper existed, the latter only
    looked at the single most-recently-completed trial's own state, with no
    protection against regressing relative to an earlier, better trial
    (molass-library#257).

    Parameters
    ----------
    jobs_dir : str
        Path to ``analysis_folder/optimized/jobs``.
    init_params : array-like, optional
        When given, a candidate best is only returned if its length matches
        ``len(init_params)`` -- guards against mismatched runs (e.g. different
        ``num_components``).

    Returns
    -------
    best_params : ndarray or None
    best_fv : float or None
    best_job : str or None
        Absolute path to the job folder the best params came from.
    """
    if not os.path.isdir(jobs_dir):
        return None, None, None

    try:
        from molass_legacy.Optimizer.StateSequence import read_callback_txt_impl
        from molass_legacy.Optimizer.Scripting import get_params
    except ImportError:
        return None, None, None

    best_fv = None
    best_job = None

    for job_name in sorted(os.listdir(jobs_dir)):
        job_dir = os.path.join(jobs_dir, job_name)
        cb_file = os.path.join(job_dir, "callback.txt")
        if not os.path.isfile(cb_file):
            continue
        try:
            fv_list, _ = read_callback_txt_impl(cb_file)
            if not fv_list:
                continue
            job_best_fv = min(entry[1] for entry in fv_list)
            if best_fv is None or job_best_fv < best_fv:
                best_fv = job_best_fv
                best_job = job_dir
        except Exception:
            continue

    if best_job is None:
        return None, None, None

    try:
        best = get_params(best_job)
        if best is not None and (init_params is None or len(best) == len(init_params)):
            return best, best_fv, best_job
    except Exception:
        pass

    return None, None, None


def _load_best_init_params(analysis_folder, init_params):
    """Load the best params from previous jobs when resuming (``clear_jobs=False``).

    Thin wrapper around :func:`find_global_best_params`.  Returns ``None`` if
    no valid previous jobs are found (so the caller falls back to the original
    ``decomp``-derived ``init_params``).
    """
    jobs_dir = os.path.join(analysis_folder, "optimized", "jobs")
    best, best_fv, best_job = find_global_best_params(jobs_dir, init_params)
    if best is None:
        return None
    print(f"Resume: loading best params from {os.path.basename(best_job)} "
          f"(fv={best_fv:.4f}) as init_params.")
    return best


def build_pipeline_recipe(decomposition, method='BH', model=None, num_components=None,
                           decomp_params=None, trim_params=None, baseline_params=None,
                           ssd=None, niter=None, **extra):
    """Build the common core of a ``pipeline_recipe`` dict (recipe.json).

    Single source of truth for the fields that must survive recipe-based
    SSD reconstruction (``RecipeRunner.rebuild_decomposition_from_recipe``,
    used by the subprocess optimizer path, Resume, and Open Existing
    Analysis / notebook restore). Shared by ``_build_auto_recipe()`` (this
    module's own auto-construct path) and external recipe builders such as
    molass-gui's ``UpgradedView`` -- a field captured here is never missed
    by one caller but not the other (see molass-library#292, which tracked
    down exactly that: #291's ``uv_pickat``/``xr_pickat`` fix only reached
    ``_build_auto_recipe()``'s dict, not molass-gui's separate hand-built one).

    Parameters
    ----------
    decomposition : Decomposition
        Supplies ``num_components``/``model`` defaults (below), and --
        unless ``ssd`` is given -- ``decomposition.ssd`` for
        ``uv_pickat``/``xr_pickat``.
    method : str, optional
        Optimization method ('BH' or 'DE'). Stored lowercased. Default 'BH'.
    model : str, optional
        Column model code (e.g. 'egh', 'sdm', 'grm'). Defaults to
        ``decomposition.xr_ccurves[0].model``.
    num_components : int, optional
        Defaults to ``decomposition.num_components``.
    decomp_params : dict, optional
        Forwarded to ``quick_decomposition(**decomp_params)`` on reconstruction.
        Default ``{}``.
    trim_params : dict, optional
        Forwarded to ``trimmed_copy(**trim_params)`` on reconstruction.
        Default ``{}``.
    baseline_params : dict, optional
        Forwarded to ``corrected_copy(**baseline_params)`` on reconstruction.
        Default ``{}``.
    ssd : SecSaxsData, optional
        Explicit SSD (or trimmed SSD) to read ``uv_pickat``/``xr_pickat``
        from, overriding ``decomposition.ssd``. Use this when the caller
        holds its own, separately-trimmed SSD (e.g. GUI code) that is the
        authoritative source for these values.
    niter : int, optional
        Number of optimizer iterations. Omitted from the recipe if ``None``
        (not every caller tracks this -- e.g. molass-gui's own recipe
        doesn't set it).
    **extra
        Additional keys merged into the result as-is (e.g. ``pore_dist``,
        ``auto_constraint``, ``xr_ranks``, ``frozen_components``) -- passed
        through unchanged, no validation.

    Returns
    -------
    dict
        A JSON-serializable ``pipeline_recipe`` dict.
    """
    resolved_model = model if model is not None else decomposition.xr_ccurves[0].model
    effective_ssd = ssd if ssd is not None else getattr(decomposition, 'ssd', None)
    decomp_params = dict(decomp_params) if decomp_params is not None else {}
    if 'proportions' in decomp_params:
        # Record the resolved default: otherwise a later change of the library
        # default silently alters the initial decomposition rebuilt from this
        # recipe (#299; the default changed with #295).
        from molass.Decompose.RgOrder import DEFAULT_RG_ORDER_WEIGHT
        decomp_params.setdefault('rg_order_weight', DEFAULT_RG_ORDER_WEIGHT)
    import molass
    recipe = {
        "num_components": num_components if num_components is not None else decomposition.num_components,
        "model": resolved_model,
        "method": method.lower(),
        "molass_version": str(molass.__version__),
        "decomp_params": decomp_params,
        "trim_params": trim_params if trim_params is not None else {},
        "baseline_params": baseline_params if baseline_params is not None else {},
    }
    if niter is not None:
        recipe["niter"] = niter
    # uv_pickat/xr_pickat: the wavelength (nm) / q-value (A^-1) SSD(...) was
    # constructed with (see DataObjects.SecSaxsData's uv_pickat/xr_pickat kwargs).
    # Captured here -- not just in trim_params/baseline_params -- because these
    # are set at SSD() construction time, before trimming/baseline correction
    # even happen. Without this, RecipeRunner.rebuild_decomposition_from_recipe()
    # would silently rebuild SSD(in_folder) with the library defaults (280 nm /
    # 0.02 A^-1) instead of whatever non-default value the caller originally
    # used -- producing a UV/XR elution curve rescaled relative to the one the
    # decomposition/optimization was actually fit against (#291).
    uv_pickat = getattr(getattr(effective_ssd, 'uv', None), 'pickat', None)
    xr_pickat = getattr(getattr(effective_ssd, 'xr', None), 'pickat', None)
    if uv_pickat is not None:
        recipe["uv_pickat"] = uv_pickat
    if xr_pickat is not None:
        recipe["xr_pickat"] = xr_pickat
    # Recorded only when switched off (the default is on, so existing recipes stay as they are): the rebuild
    # trims again, possibly in another process, and must trim the same frames the caller worked with.
    from molass.Global.Options import get_molass_options
    if get_molass_options('anomaly_handling') is False:
        recipe["anomaly_handling"] = False
    # The angular range (the lowest q kept) the trimming chose, as point indices: the rebuild must use the
    # same range, and the default policy for it may differ from the one the caller worked with (#342).
    # Recipes without this key were written before it existed and are rebuilt with the former default
    # ('guinier', see RecipeRunner).
    trimming = getattr(effective_ssd, 'trimming', None)
    xr_slices = getattr(trimming, 'xr_slices', None)
    if xr_slices is not None and xr_slices[0] is not None and 'xr_qr' not in recipe["trim_params"]:
        recipe["xr_qr"] = [int(xr_slices[0].start), int(xr_slices[0].stop)]
    # The name of a bundled molass_data sample, when that is the input: unlike the absolute path stored in
    # jobs/NNN/in_folder.txt it is valid on every machine (#348). Taken from the data files the SSD
    # was loaded from, which its trimmed/corrected copies keep.
    datafiles = getattr(effective_ssd, 'datafiles', None)
    if datafiles:
        from molass.Rigorous.RecipeRunner import bundled_dataset_name
        dataset = bundled_dataset_name(os.path.dirname(datafiles[0]))
        if dataset is not None:
            recipe["dataset"] = dataset
    # Which components may front in the rigorous stage (molass-library#350). Absent in recipes written before
    # the policy existed: RecipeRunner rebuilds those with the former bounds ('legacy').
    from molass.Rigorous.FrontingPolicy import recipe_flags
    fronting = recipe_flags(decomposition)
    if fronting is not None:
        recipe["fronting"] = fronting
    recipe.update(extra)
    return recipe


def with_provenance(recipe, analysis_folder, note=None):
    """``recipe`` plus the note and the analysis folder name (molass-library#357).

    ``note``: why the analysis exists. ``analysis_folder_name``: the folder's name when it was first
    created, so that a later renaming or move can be detected. A folder that is continued (resume,
    next job) keeps what an earlier ``recipe.json`` recorded unless the caller gives a new note.
    """
    previous = {}
    if analysis_folder:
        import json
        path = os.path.join(analysis_folder, 'optimized', 'recipe.json')
        try:
            with open(path) as f:
                previous = json.load(f)
        except (OSError, ValueError):
            previous = {}
    extra = {}
    kept_note = note if note is not None else recipe.get('note', previous.get('note'))
    if kept_note is not None:
        extra['note'] = str(kept_note)
    name = recipe.get('analysis_folder_name', previous.get('analysis_folder_name'))
    if name is None and analysis_folder:
        name = os.path.basename(os.path.normpath(analysis_folder))
    if name:
        extra['analysis_folder_name'] = name
    # what job 000 started from (#396): a continued folder keeps it, a new seed replaces it
    for key in ('seeded_from', 'seed_params', 'forked_from'):
        if key not in recipe and previous.get(key) is not None:
            extra[key] = previous[key]
    return dict(recipe, **extra)


def _build_auto_recipe(decomposition, method='BH', niter=20, frozen_components=None,
                        frozen_param_groups=None, function_code=None, seed_params=None, fronting=None):
    """Build a recipe dict from a decomposition for backward-compat auto-construction.

    Captures every parameter that affects optimizer construction so that
    ``RecipeRunner.create_optimizer_from_recipe`` (subprocess path) and
    ``Decomposition.load_analysis_session()`` (Resume / View Result) don't
    silently diverge from what the caller actually asked for (issue #260).
    """
    recipe = build_pipeline_recipe(decomposition, method=method, niter=niter)
    if fronting is not None:
        recipe["fronting"] = list(fronting)
    if frozen_components is not None:
        recipe["frozen_components"] = list(frozen_components)
    if frozen_param_groups is not None:
        recipe["frozen_param_groups"] = list(frozen_param_groups)
    if function_code is not None:
        recipe["function_code"] = function_code
    if seed_params is not None:
        import numpy as _np
        recipe["seed_params"] = _np.asarray(seed_params).tolist()
    return recipe


THREAD_VARIABLES = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")


def settings_name_for(analysis_folder):
    """A folder name for the settings and logs of the optimizer subprocess of an analysis: its folder name plus 6 hex digits of a hash of its full path
    (molass-library#410: two analyses never share it, the same analysis always does)."""
    import hashlib
    import re
    full = os.path.abspath(analysis_folder)
    base = re.sub(r"[^A-Za-z0-9_.-]+", "_", os.path.basename(os.path.normpath(full)))[:40].strip(".") or "analysis"
    return f"{base}_{hashlib.sha1(full.lower().encode('utf-8')).hexdigest()[:6]}"


def launch_settings(threads, analysis_folder):
    """``(extra environment, info)`` for the optimizer subprocess: the thread limits of the numerical libraries when ``threads`` is given, and
    ``MOLASS_SETTINGS_NAME`` (settings and logs folder of the legacy code under ``~/.KekTools``) derived from the analysis folder unless the caller set
    the variable. ``info`` (``threads``, ``settings_name``) goes into the run manifest."""
    extra = {}
    if threads is not None:
        extra.update({name: str(int(threads)) for name in THREAD_VARIABLES})
    name = os.environ.get("MOLASS_SETTINGS_NAME", "").strip()
    if not name:
        name = settings_name_for(analysis_folder)
        extra["MOLASS_SETTINGS_NAME"] = name
    return extra, {"threads": None if threads is None else int(threads), "settings_name": name}


@contextlib.contextmanager
def optimizer_environment(extra):
    """Add ``extra`` to the environment of the optimizer subprocess that ``BackRunner.run`` starts, and to nothing else: the legacy code of this
    process reads ``MOLASS_SETTINGS_NAME`` whenever it saves its settings, so the variable must not change in ``os.environ`` meanwhile."""
    import molass_legacy.Optimizer.BackRunner as backrunner
    real = backrunner.subprocess

    class _Subprocess:
        def __getattr__(self, name):
            return getattr(real, name)

        @staticmethod
        def Popen(*args, env=None, **kwargs):
            merged = dict(os.environ if env is None else env)
            merged.update(extra)
            return real.Popen(*args, env=merged, **kwargs)

    backrunner.subprocess = _Subprocess()
    try:
        yield
    finally:
        backrunner.subprocess = real


def make_rigorous_decomposition_impl(decomposition, rgcurve, analysis_folder=None, niter=20, method="BH", frozen_components=None, frozen_param_groups=None, trimmed_ssd=None, clear_jobs=True, function_code=None, in_process=False, monitor=True, async_=True, progress='dashboard', max_trials=0, debug=False, _dry_run=False, ns_narrow_bounds=True, ns_adaptive_nsteps=False, ns_nsteps=None, solver_kwargs=None, seed_params=None, constraints=None, pipeline_recipe=None, fronting=None, note=None, seed_source=None, seed=1234, threads=None, _recipe_seed=None):
    """
    Make a rigorous decomposition using a given RG curve.

    Parameters
    ----------
    decomposition : Decomposition
        The initial decomposition to refine (built on corrected data).
    rgcurve : RgComponentCurve
        The Rg component curve to use for refinement.
    analysis_folder : str, optional
        The folder to save analysis results.
    niter : int, optional
        Iteration budget.  Meaning depends on ``method``:

        * ``'BH'``: literal number of Basin-Hopping outer steps (default 20).
        * ``'NS'``: multiplied by 7 000 to form ``max_ncalls`` for UltraNest
          (``niter=20`` → 140 000 likelihood evaluations).

        Default 20.
    method : str, optional
        Optimization algorithm: ``'BH'`` (Basin-Hopping, default) or
        ``'NS'`` (Nested Sampling / UltraNest).
    frozen_components : list of int, optional
        0-based indices of protein components to freeze during optimization.
        Their EGH shape parameters, Rg, and UV scale will be held constant
        at the values from the initial decomposition.
    trimmed_ssd : SecSaxsData, optional
        Trimmed but not baseline-corrected SSD.  When provided, the optimizer
        fits against this data (with baseline as a free parameter) instead of
        the corrected data in decomposition.ssd.
    clear_jobs : bool, optional
        If True (default), clear existing job folders before starting.
    in_process : bool, optional
        If False (default), use the recipe-based subprocess path -- rebuilds the
        SSD pipeline inside a subprocess from an (auto-constructed, if not
        supplied) ``pipeline_recipe``. Isolates the optimizer from crashes and
        from live-dashboard redraw overhead, which matters most for the long,
        dedicated-experiment runs rigorous optimization is typically used for.
        Set ``True`` to run in this Python process instead -- the
        library-prepared optimizer (with the live dsets, base curves, and
        spectral vectors built above) is the one that runs, with no
        re-derivation from disk and no parent/subprocess divergence. Useful for
        short/exploratory runs, or when ``constraints=`` must stay active.

        **Subprocess lifecycle** (``in_process=False``):

        * The subprocess is an independent OS process.  It is **not** killed
          by a Jupyter kernel interrupt (SIGINT).
        * On normal kernel restart (SIGTERM) an ``atexit`` handler terminates
          the subprocess automatically.
        * On force-kill (SIGKILL) the subprocess becomes an orphan and
          continues until it finishes.  The next ``optimize_rigorously()``
          call creates a new ``MplMonitor`` which reads
          ``active_processes.json`` and terminates the orphan.
        * To stop a running subprocess explicitly::

              run_info.stop()   # cooperative signal + p.terminate()

        See ``molass-library/Copilot/DESIGN_split_optimizer_architecture.md``.
    monitor : bool, optional
        Controls the ``MplMonitor`` ipywidgets dashboard.  When True
        (default), a live dashboard is shown whether the run is in-process
        or subprocess.  When False, no dashboard is created — the run
        proceeds silently.  Use ``monitor=False`` for batch / comparison
        runs (e.g. ``compare_optimization_paths``) where the widget is not
        needed.
    progress : str or None, optional
        **Deprecated and ignored** — use ``monitor=True``/``False`` instead.
        Kept in the signature only for backward compatibility.
    debug : bool, optional
        If True, enable debug mode with additional output.
    note : str, optional
        Why this analysis exists; stored in ``recipe.json`` (``note``, molass-library#357), together with the
        name of the analysis folder at creation (``analysis_folder_name``).

    Returns
    -------
    Decomposition
        The refined decomposition object.
    """
    # NS (UltraNest) segfaults in-process (molass-library#138).
    # Auto-route to the subprocess path which has a working MplMonitor dashboard.
    _NS_METHODS = {'NS'}
    if in_process and method in _NS_METHODS:
        in_process = False

    # CMA with in_process=True, async_=True crashes the Jupyter kernel with
    # STATUS_ACCESS_VIOLATION (0xC0000005) on Windows / Python 3.14+.
    # Root cause: IPython's ProactorEventLoop (IOCP) runs concurrently with the
    # optimizer's daemon thread executing NumPy BLAS code after the cell returns.
    # Fall back to in_process=False (subprocess) which keeps the cell non-blocking
    # and preserves the MplMonitor dashboard — the normal user experience.
    # See molass-library#193 and 21c_cma_inprocess_repro.ipynb for full investigation.
    _ASYNC_CRASH_METHODS = {'CMA'}
    if in_process and async_ and method in _ASYNC_CRASH_METHODS:
        import warnings as _w
        _w.warn(
            f"optimize_rigorously(in_process=True, async_=True, method={method!r}) "
            "crashes the Jupyter kernel on Windows/Python 3.14+ (STATUS_ACCESS_VIOLATION). "
            "Falling back to in_process=False (subprocess). "
            "The MplMonitor dashboard remains available. "
            "See molass-library#193.",
            UserWarning,
            stacklevel=3,
        )
        in_process = False

    # progress parameter is deprecated and ignored — monitor=True/False is the
    # single control for the dashboard in both in_process paths.

    # ── Idempotency guard (molass-library#151) ──────────────────────────
    # Before doing any expensive setup, check whether a run is already live
    # for this analysis_folder / in-process thread.  If so, return the
    # existing RunInfo with a RuntimeWarning instead of starting a second run.
    import molass.Rigorous.RunInfo as _run_info_mod
    if in_process and async_:
        _existing = None
        _ref = _run_info_mod._active_inprocess
        if _ref is not None:
            _existing = _ref()   # dereference weak reference
        if _existing is not None and _existing.is_alive:
            import warnings
            warnings.warn(
                "An in-process optimization is already running "
                f"(analysis_folder={_existing.analysis_folder!r}). "
                "Returning the existing RunInfo instead of starting a new run.",
                RuntimeWarning, stacklevel=3,
            )
            return _existing
    elif not in_process and analysis_folder is not None:
        _recovered = _run_info_mod.RunInfo.reconnect(
            analysis_folder, raise_if_not_found=False
        )
        if _recovered is not None and _recovered._is_subprocess_alive():
            import warnings
            warnings.warn(
                "An optimization subprocess is already running for "
                f"analysis_folder={analysis_folder!r}. "
                "Returning the reconnected RunInfo instead of starting a new run.",
                RuntimeWarning, stacklevel=3,
            )
            return _recovered
    # ────────────────────────────────────────────────────────────────────

    # Normalize analysis_folder to an absolute path so that RunInfo,
    # _jobs_dir, write_run_manifest, and MplMonitor are all immune to
    # os.chdir() calls made by the async optimizer thread inside
    # InProcessRunner.run_optimizer_in_process().  A relative path stored
    # in SerialSettings or RunInfo.analysis_folder resolves against
    # whatever CWD is current at the time it is used — after the thread
    # calls os.chdir(work_folder) that CWD is jobs/000/, producing the
    # doubled path  ...jobs/000/<rel>/optimized/monitor.log.
    if analysis_folder is not None:
        analysis_folder = os.path.abspath(analysis_folder)

    if debug:
        import molass.Rigorous.LegacyBridgeUtils
        reload(molass.Rigorous.LegacyBridgeUtils)
        import molass.Rigorous.FunctionCodeUtils
        reload(molass.Rigorous.FunctionCodeUtils)
    from molass.Rigorous.LegacyBridgeUtils import (prepare_rigorous_folders,
                                                    make_dsets_from_decomposition,
                                                    make_basecurves_from_decomposition,
                                                    construct_legacy_optimizer
                                                    )

    # Warn when Pattern A is used (no trimmed_ssd, but decomposition.ssd is corrected).
    # Pattern B (trimmed_ssd=trimmed) is recommended: the optimizer fits baseline
    # as a free parameter on uncorrected data, avoiding any LPM bias baked into D.
    # Pattern A is mathematically valid at the global optimum but pre-commits to
    # the LPM baseline, which can be biased (e.g. negative on anomaly datasets).
    # See molass-library#163 (comment) and #164 for background.
    #
    # PLACEMENT: keep this block ABOVE the `with _stack:` context manager below, so the warning is
    # raised at the caller's stack level (the block now re-emits user-facing warnings on exit, #404).
    if trimmed_ssd is None and getattr(decomposition.ssd, 'corrected', False):
        import warnings as _w
        _w.warn(
            "optimize_rigorously() is running on corrected data (Pattern A). "
            "The recommended approach is to pass trimmed_ssd=<your trimmed SSD> (Pattern B), "
            "which lets the optimizer fit the baseline as a free parameter on uncorrected data. "
            "This is safe to ignore, but may produce a suboptimal initial baseline "
            "if the LPM correction is biased.",
            UserWarning,
            stacklevel=3,   # chain: user cell → Decomposition.optimize_rigorously → here
        )

    # If the trimmed data has anomaly-masked frames, interpolate them
    # on a copy so the optimizer doesn't try to fit physically anomalous
    # signal.  This mirrors corrected_copy()'s _interpolate_excluded step.
    # The exclude mask is resolved from the *corrected* SSD because
    # auto-detection (recognition_curve.y < 0) only works after baseline
    # subtraction — uncorrected sums remain positive.
    if trimmed_ssd is not None:
        trimmed_ssd = _apply_anomaly_interpolation(trimmed_ssd, corrected_ssd=decomposition.ssd)

    # monitor=True builds an MplMonitor ipywidgets dashboard in THIS process.
    # Outside a notebook/IPython kernel, or when the active matplotlib backend
    # is an interactive GUI toolkit (Tk/Qt/Wx/GTK), ipywidgets/matplotlib display
    # calls from the async background thread can crash the whole process
    # (Tcl_AsyncDelete or similar) instead of failing gracefully -- degrade to
    # monitor=False with a warning rather than crash.  Placed above _dry_run
    # so tests can verify the warning without running the full pipeline.
    if monitor and not _has_ipython_display():
        import warnings as _w
        _w.warn(
            "monitor=True has no effect outside a Jupyter/IPython notebook -- "
            "the live dashboard requires ipywidgets display support. Falling back "
            "to monitor=False. Pass monitor=False explicitly to silence this warning.",
            UserWarning, stacklevel=3,
        )
        monitor = False
    elif monitor and _is_interactive_gui_backend():
        import warnings as _w
        import matplotlib as _mpl
        _w.warn(
            f"monitor=True is unsafe with the active matplotlib backend "
            f"({_mpl.get_backend()!r}) -- MplMonitor's background watcher thread "
            "draws into it, which can crash the whole process (e.g. "
            "Tcl_AsyncDelete for TkAgg) instead of failing gracefully. Falling back "
            "to monitor=False. Run '%matplotlib inline' (or select the ipympl/widget "
            "backend) before calling optimize_rigorously(monitor=True), or pass "
            "monitor=False explicitly to silence this warning.",
            UserWarning, stacklevel=3,
        )
        monitor = False

    # The random seed of the optimizer and the thread limit of its subprocess (#408, #410): checked before anything is made.
    if isinstance(seed, bool) or int(seed) != seed:
        raise ValueError(f"seed must be an integer (the random seed of the optimizer), not {seed!r}. Nothing was started.")
    seed = int(seed)
    if threads is not None:
        if isinstance(threads, bool) or int(threads) != threads or threads < 1:
            raise ValueError(f"threads must be a positive integer or None, not {threads!r}. Nothing was started.")
        if in_process:
            import warnings as _w
            _w.warn("threads limits the optimizer subprocess (in_process=False) only; it is ignored for in_process=True "
                    "(set OMP_NUM_THREADS before importing numpy, or use threadpoolctl)", UserWarning, stacklevel=3)

    # Dry-run mode: fire all pre-flight checks (above) and return without
    # building the optimizer.  Used by tests to verify warnings and guards
    # without running the full heavy pipeline.  (molass-library#165)
    if _dry_run:
        return None

    # Capture user-supplied constraints before auto-apply may add LumpingConstraint.
    _original_user_constraints = constraints

    # Auto-apply LumpingConstraint for any method with 3+ components
    # (molass-library#234, extended to BH). Condition + consequences live in
    # ConstraintDefaults so RecipeRunner.py's subprocess mirror can't drift
    # from this one (molass-library#255).
    # pipeline_recipe['auto_constraint']=False opts out even when the other
    # conditions hold -- for callers (e.g. molass-gui) whose decomposition's
    # peak positions come from a low-confidence internal fallback (not a
    # choice the end user actually made) rather than real evidence. Absent
    # or True (the default) preserves existing behavior for plain script/
    # notebook callers, who wrote proportions=... (or nothing) themselves.
    # PLACEMENT: above `with _stack:` -- see the comment of the Pattern A warning above.
    _auto_constraint_ok = pipeline_recipe is None or pipeline_recipe.get('auto_constraint', True)
    if constraints is None and _auto_constraint_ok and len(decomposition.xr_ccurves) >= 3:
        import warnings as _w
        from molass.Rigorous.ConstraintDefaults import get_constraint_and_overrides
        # Prefer _source_decomp (set by copy_with_new_components on every upgrade)
        # over decomposition itself.  EGH source curves give more reliable peak
        # positions for zone boundaries than physics-model (SDM/EDM/LKM) curves.
        # _parent is a fallback for paths that bypass copy_with_new_components.
        _lc_source = getattr(decomposition, '_source_decomp',
                             getattr(decomposition, '_parent', decomposition))
        _constraint_weight = pipeline_recipe.get('constraint_weight') if pipeline_recipe else None
        constraints, _overrides = get_constraint_and_overrides(
            method, len(decomposition.xr_ccurves), _lc_source, weight=_constraint_weight)
        _auto_lc = constraints[0]
        solver_kwargs = dict(solver_kwargs or {})
        solver_kwargs.update(_overrides)
        _w.warn(
            f"optimize_rigorously(method='{method}') automatically applied "
            "LumpingConstraint to prevent component collapse "
            f"(boundaries={_auto_lc.boundaries.tolist()}, "
            f"ref_labels={_auto_lc.ref_labels}). "
            "Pass constraints=[] to opt out.",
            UserWarning,
            stacklevel=3,
        )

    # When constraints are active (auto-applied above, or user-supplied), disable
    # DE's tol-based early convergence: penalty terms reshape the fitness landscape
    # so std(energies) fires too early. setdefault is a no-op for the auto-applied
    # case (already set via get_constraint_and_overrides above).
    if constraints and method == 'DE':
        solver_kwargs = dict(solver_kwargs or {})
        solver_kwargs.setdefault('de_tol', 0)

    # #249: warn when USER-supplied constraints cannot be transferred to recipe subprocess.
    # Only fires for constraints the caller passed explicitly — not auto-applied LumpingConstraint
    # (which is handled via method in recipe.json, so no warning needed for that case).
    # PLACEMENT: above `with _stack:` -- see the comment of the Pattern A warning above.
    _user_constraints = constraints  # at this point only user-supplied constraints remain
    # After the DE auto-apply block, constraints may include auto-added LumpingConstraint;
    # we track whether the user originally passed anything non-None and non-empty.
    if not in_process and _original_user_constraints:
        import warnings as _w
        _w.warn(
            "optimize_rigorously(in_process=False): explicit constraints= are applied to the "
            "parent optimizer but are NOT transferred to the recipe subprocess. "
            "Use in_process=True to ensure constraints are active during optimization.",
            UserWarning,
            stacklevel=3,
        )

    # Step 3: auto-construct recipe when subprocess path is used without one.
    # This is the normal default flow (in_process=False is now the default),
    # not a deprecated fallback -- see Copilot/refactor/DESIGN_default_in_process_reversal.md.
    # Which components may front (molass-library#350): an explicit `fronting` wins, then a given recipe,
    # then the decomposition's own policy / the quick EGH fit.
    from molass.Rigorous.FrontingPolicy import resolve_fronting
    if fronting is None and pipeline_recipe is not None and pipeline_recipe.get('fronting') is not None:
        fronting_flags = [bool(v) for v in pipeline_recipe['fronting']]
    else:
        fronting_flags = resolve_fronting(decomposition, fronting)
    if pipeline_recipe is not None and fronting_flags is not None and pipeline_recipe.get('fronting') != fronting_flags:
        pipeline_recipe = dict(pipeline_recipe, fronting=fronting_flags)

    if not in_process and pipeline_recipe is None:
        # Resolve function_code before recipe construction so it round-trips
        # through recipe.json (issue #260) -- the later detection below becomes
        # a no-op once this has run.
        if function_code is None:
            from .FunctionCodeUtils import detect_function_code
            function_code = detect_function_code(decomposition)
        pipeline_recipe = _build_auto_recipe(
            decomposition, method, niter=niter,
            frozen_components=frozen_components,
            frozen_param_groups=frozen_param_groups,
            function_code=function_code,
            seed_params=seed_params,
            fronting=fronting_flags,
        )

    if seed_params is not None:
        # A seed that does not fit used to be ignored: the warning for it was raised where all warnings are
        # suppressed, so the run silently started from the estimator instead (#396). Check before any folder exists.
        import numpy as _np
        _seed = _np.asarray(seed_params, dtype=float).ravel()
        _expected = decomposition.get_rigorous_param_count()
        if len(_seed) != _expected:
            raise ValueError(
                f"seed_params has {len(_seed)} entries but this decomposition ({decomposition.xr_ccurves[0].model}, "
                f"{decomposition.num_components} components) has {_expected} parameters: the seed was made for "
                "another model, component count or function_code. Nothing was started.")
        if not _np.all(_np.isfinite(_seed)):
            raise ValueError("seed_params contains NaN or infinite values. Nothing was started.")
        if pipeline_recipe is not None:
            # what job 000 started from, so that the folder can tell it later (also for a recipe given by the caller)
            pipeline_recipe = dict(pipeline_recipe, seed_params=_seed.tolist(),
                                   seeded_from=seed_source if seed_source is not None else "seed_params")

    if pipeline_recipe is not None:
        # the random seed of the optimizer (not the starting vector, which is ``seed_params``); with num_jobs the
        # recipe keeps the seed of the call, ``seed`` is that of this round (#460)
        pipeline_recipe = dict(pipeline_recipe, optimizer_seed=seed if _recipe_seed is None else int(_recipe_seed))
        pipeline_recipe = with_provenance(pipeline_recipe, analysis_folder, note)
    # Suppress verbose legacy output unless debug=True.
    # The pre-optimization pipeline (folder setup, dataset construction,
    # baseline fitting, optimizer construction, parameter preparation)
    # produces many diagnostic prints from molass-legacy internals that
    # are not actionable for the caller.
    # Note: always suppresses (not gated by quiet option) because the noise
    # from the rigorous pipeline is never useful in normal operation.
    # If you need a temporary diagnostic print anywhere in or below this
    # block, use _debug_print() (module-level, above) -- plain print() is
    # silently swallowed here, in prepare_rigorous_folders(), and in
    # BackRunner.run(), which all run inside/after this suppression.
    import io, warnings as _warnings
    from contextlib import redirect_stdout, redirect_stderr, ExitStack

    _stack = ExitStack()
    if not debug:
        from molass.Global.Quiet import quiet_legacy
        # Discards the legacy output; warnings meant for the user are shown when the block is left (#404).
        _stack.enter_context(quiet_legacy())

    # Capture the original input data folder before prepare_rigorous_folders may
    # overwrite the global 'in_folder' setting with the temp export directory.
    from molass_legacy.SerialAnalyzer.DataUtils import get_in_folder as _get_in_folder_raw
    _original_in_folder = _get_in_folder_raw()

    with _stack:
        dsets, basecurves, baseparams, exported = prepare_rigorous_folders(decomposition, rgcurve, analysis_folder=analysis_folder, data_ssd=trimmed_ssd, debug=debug, pipeline_recipe=pipeline_recipe)

        # Drop a breadcrumb so external observers can find this run even
        # while the kernel is busy.  See molass/Rigorous/RunRegistry.py.
        # 'phase' is a finer-grained, purely diagnostic complement to
        # 'status' (starting/running/completed/failed) -- narrows down where
        # a mid-setup crash happened without needing live print-tracing.
        try:
            from molass.Rigorous.RunRegistry import write_run_manifest
            write_run_manifest(
                analysis_folder,
                role="analysis",
                method=method,
                niter=niter,
                in_process=in_process,
                monitor=monitor,
                analysis_folder=analysis_folder,
                seed=seed,
                status="starting",
                phase="folders_prepared",
            )
        except Exception:
            pass

        # Determine which SSD the optimizer actually sees (for settings, floor, etc.)
        data_ssd = trimmed_ssd if trimmed_ssd is not None else decomposition.ssd

        # DataTreatment
        from molass_legacy.SecSaxs.DataTreatment import DataTreatment
        trimming = 2
        correction = 1
        unified_baseline_type = 1
        treat = DataTreatment(route="v2", trimming=trimming, correction=correction, unified_baseline_type=unified_baseline_type)
        treat.save()
        if exported:
            # The exported data is already trimmed. Override the restrict_lists
            # so the subprocess sees identity slices (full range of exported data)
            # instead of slices referencing the original raw dimensions.
            _set_identity_restrict_lists(data_ssd)
        else:
            from molass.Rigorous.LegacyBridgeUtils import update_legacy_trimming_settings
            update_legacy_trimming_settings(decomposition.ssd)

        # construct legacy optimizer
        spectral_vectors = data_ssd.get_spectral_vectors()
        model = decomposition.xr_ccurves[0].model
        num_components = decomposition.num_components

        # Auto-select G1200 (SDM-Gamma) when the decomposition uses a
        # Gamma-distributed SdmColumn (k != 1.0).  See issue #89.
        if function_code is None:
            from .FunctionCodeUtils import detect_function_code
            function_code = detect_function_code(decomposition)

        try:
            from molass.Rigorous.RunRegistry import update_run_manifest
            update_run_manifest(analysis_folder, phase="constructing_optimizer")
        except Exception:
            pass

        optimizer = construct_legacy_optimizer(dsets, basecurves, spectral_vectors, num_components=num_components, model=model, method=method, function_code=function_code, fronting=fronting_flags, debug=debug)
        optimizer.set_xr_only(not data_ssd.has_uv())
        if frozen_components is not None:
            optimizer.freeze_components(frozen_components)
        if frozen_param_groups is not None:
            optimizer.freeze_param_groups(frozen_param_groups)

        from molass_legacy.Optimizer.Scripting import set_optimizer_settings
        set_optimizer_settings(num_components=num_components, model=model, method=method,
                               ns_narrow_bounds=ns_narrow_bounds, ns_adaptive_nsteps=ns_adaptive_nsteps, ns_nsteps=ns_nsteps,
                               **(solver_kwargs or {}))
        # make init_params
        init_params = decomposition.make_rigorous_initparams(baseparams)
        # Tracks whether init_params was overridden from a known-good point
        # (seed_params or resume) rather than the plain estimator-derived
        # guess -- used below to concentrate DE's population around it
        # (issue: DE reseeding was a no-op vs BH's, see molass-library#259).
        _seeded_from_known_point = False
        # seed_params: user-supplied override (e.g. seed DE from a prior BH result).
        # Takes priority over both the estimator-derived init and the resume path.
        if seed_params is not None:
            import numpy as _np
            _seed = _np.asarray(seed_params)
            if len(_seed) != len(init_params):
                # checked before any folder is made; this guards the paths that bypass that check
                raise ValueError(
                    f"seed_params length {len(_seed)} does not match the estimator-derived length {len(init_params)}")
            init_params = _seed
            _seeded_from_known_point = True
        # When resuming (clear_jobs=False), override with the best params found
        # across previous jobs — starting from the best known point is almost
        # always better than starting from the initial decomp params (#169).
        elif not clear_jobs:
            _resume_init = _load_best_init_params(analysis_folder, init_params)
            if _resume_init is not None:
                init_params = _resume_init
                _seeded_from_known_point = True
        if _seeded_from_known_point and method == 'DE':
            # Without this, DE's population is built via latinhypercube (full
            # [0,10] box) regardless of init_params -- only ONE of popsize*n_params
            # individuals (the x0= member) reflects the seed, so a known-good point
            # barely influences the search. This concentrates the WHOLE population
            # around it instead, giving DE the same "polish near the best" behavior
            # BH already gets from x0 alone. See SolverDE.minimize() / molass-library#259.
            optimizer._de_use_tight_init = True
        optimizer.prepare_for_optimization(init_params)
        try:
            # a start outside the bounds is clipped by the optimizer and the run then starts from another model (molass-library#475)
            from molass.Rigorous.StartBounds import warn_start_outside_bounds
            warn_start_outside_bounds(init_params, optimizer.real_bounds, model=model, num_components=num_components, stacklevel=3, optimizer=optimizer)
        except Exception:
            pass

        try:
            from molass.Rigorous.RunRegistry import update_run_manifest
            update_run_manifest(analysis_folder, phase="optimizer_ready")
        except Exception:
            pass

        # Inject pluggable constraint hooks (e.g. LumpingConstraint).
        # Constraints survive module reloads because _constraints is an
        # instance attribute; BasicOptimizer.compute_fv reads it via
        # getattr(self, '_constraints', []).
        if constraints:
            optimizer._constraints = list(constraints)

    # run optimization (outside _quiet — subprocess launch message is useful)
    from molass_legacy.Optimizer.Scripting import run_optimizer
    x_shifts = dsets.get_x_shifts()

    if in_process:
        # In-process path: skip subprocess + MplMonitor entirely.  The
        # optimizer object built above is the one that runs.  This
        # eliminates the parent/subprocess data-derivation divergence
        # diagnosed in #117 / #119 — there is no second derivation.
        # See molass-library/Copilot/DESIGN_split_optimizer_architecture.md.
        if debug:
            import molass_legacy.Optimizer.InProcessRunner
            reload(molass_legacy.Optimizer.InProcessRunner)
        from molass_legacy.Optimizer.InProcessRunner import run_optimizer_in_process

        if debug:
            import molass.Rigorous.RunInfo
            reload(molass.Rigorous.RunInfo)
        from molass.Rigorous.RunInfo import RunInfo
        run_info = RunInfo(
            ssd=decomposition.ssd, optimizer=optimizer, dsets=dsets,
            init_params=init_params, monitor=None,
            analysis_folder=analysis_folder, decomposition=decomposition,
            rgcurve=rgcurve,
        )

        def _run_in_process():
            # Pass a callback so run_info.work_folder is set as soon as the
            # job folder is allocated — before solve() starts.  This lets the
            # MplMonitor watch thread initialize job_state and render the upper
            # plot panel without waiting for the full run to finish. (#132)
            def _on_folder_ready(wf):
                run_info.work_folder = wf

            _result, _work_folder = run_optimizer_in_process(
                optimizer, init_params, niter=niter, method=method,
                x_shifts=x_shifts, clear_jobs=clear_jobs, debug=debug,
                work_folder_callback=_on_folder_ready,
                stop_event=run_info._stop_event,
                seed=seed,
                ns_narrow_bounds=ns_narrow_bounds,
                ns_adaptive_nsteps=ns_adaptive_nsteps,
                ns_nsteps=ns_nsteps,
            )

            # Breadcrumb: drop a manifest in the work folder too, and update
            # the analysis-folder manifest with completion + work_folder link.
            try:
                from molass.Rigorous.RunRegistry import write_run_manifest, update_run_manifest
                write_run_manifest(
                    _work_folder,
                    role="work",
                    method=method, niter=niter,
                    in_process=True, monitor=False,
                    analysis_folder=analysis_folder,
                    status="completed",
                )
                update_run_manifest(
                    analysis_folder,
                    work_folder=_work_folder,
                    status="completed",
                )
            except Exception:
                pass

            run_info.in_process_result = _result
            run_info.work_folder = _work_folder
            run_info._async_error = None
            # Clear the module-level weak reference when the run finishes.
            import molass.Rigorous.RunInfo as _run_info_mod
            _run_info_mod._active_inprocess = None

        # Clear the jobs subfolder so _allocate_work_folder() always picks
        # jobs/000 on the next call, for BOTH async and sync (async_=False)
        # in-process paths. (#132 followup, fix for issue #236)
        if clear_jobs:
            import shutil as _shutil
            _jobs_dir = os.path.join(analysis_folder, "optimized", "jobs")
            if os.path.isdir(_jobs_dir):
                for _entry in os.listdir(_jobs_dir):
                    _ep = os.path.join(_jobs_dir, _entry)
                    if os.path.isdir(_ep):
                        _shutil.rmtree(_ep)
            os.makedirs(_jobs_dir, exist_ok=True)

        if async_:
            import threading

            _thread = threading.Thread(target=_run_in_process, daemon=True)
            run_info._async_thread = _thread
            _thread.start()

            # Register the new run as the active in-process run.
            import molass.Rigorous.RunInfo as _run_info_mod
            import weakref
            _run_info_mod._active_inprocess = weakref.ref(run_info)

            if monitor:
                from molass_legacy.Optimizer.MplMonitor import MplMonitor
                mon = MplMonitor.for_run_info(run_info, niter=niter,
                                              max_trials=max_trials,
                                              function_code=function_code)
                mon.seed = seed                 # the later trials of the monitor count up from it
                mon.create_dashboard()
                mon.show()
                mon.start_watching()
                run_info.monitor = mon
                # Store original input path so draw_suptitle shows real data folder
                # (not the temp_in_folder that prepare_rigorous_folders may set)
                mon.input_folder = _original_in_folder
                # Pass anomaly mask to monitor for consistent band display
                from molass.PlotUtils.AnomalyBands import get_anomaly_mask_from_ssd
                _jv, _mask = get_anomaly_mask_from_ssd(decomposition.ssd)
                if _jv is not None:
                    mon.anomaly_jv = _jv
                    mon.anomaly_mask = _mask
        else:
            run_info._async_thread = None
            _run_in_process()

        return run_info

    # Subprocess path: always BackRunner (recipe mode via Step 3/4).
    # monitor=True adds an external watcher dashboard (Step 5);
    # monitor=False returns immediately for batch/comparison runs.
    if debug:
        import molass_legacy.Optimizer.BackRunner
        reload(molass_legacy.Optimizer.BackRunner)
    from molass_legacy.Optimizer.BackRunner import BackRunner

    if clear_jobs:
        import shutil
        _jobs_dir = os.path.join(analysis_folder, "optimized", "jobs")
        if os.path.isdir(_jobs_dir):
            shutil.rmtree(_jobs_dir)

    runner = BackRunner(xr_only=optimizer.get_xr_only(), shared_memory=False)
    _launch_env, _launch_info = launch_settings(threads, analysis_folder)
    with optimizer_environment(_launch_env):
        runner.run(optimizer, init_params, niter=niter, seed=seed, x_shifts=x_shifts, debug=debug)
    try:
        from molass.Rigorous.RunRegistry import write_run_manifest, update_run_manifest
        sub_pid = getattr(runner.process, "pid", None)
        write_run_manifest(
            runner.working_folder,
            role="work",
            method=method, niter=niter,
            in_process=False, monitor=monitor,
            analysis_folder=analysis_folder,
            subprocess_pid=sub_pid,
            seed=seed, **_launch_info,
            status="running",
        )
        update_run_manifest(
            analysis_folder,
            work_folder=runner.working_folder,
            subprocess_pid=sub_pid,
            subprocess_returncode=None,
            seed=seed, **_launch_info,
            status="running",
        )
    except Exception:
        pass

    if debug:
        import molass.Rigorous.RunInfo
        reload(molass.Rigorous.RunInfo)
    from molass.Rigorous.RunInfo import RunInfo
    run_info = RunInfo(
        ssd=decomposition.ssd, optimizer=optimizer, dsets=dsets,
        init_params=init_params, monitor=None,
        analysis_folder=analysis_folder, decomposition=decomposition,
        rgcurve=rgcurve,
    )
    run_info.work_folder = runner.working_folder
    run_info._subprocess_process = runner.process

    # Create an empty callback.txt so the watcher fires immediately and falls back
    # to get_best_params() returning self.init_params (real params) for a correct
    # initial display — avoids the 3-4 min blank while RecipeRunner rebuilds.
    # (Writing normalized params would pass them to objective_func without to_real_params
    # conversion, producing zero curves and wrong scores.)
    try:
        import os as _os
        _cb_path = _os.path.join(runner.working_folder, 'callback.txt')
        open(_cb_path, 'w').close()
    except Exception:
        pass

    # Register atexit so the subprocess is terminated on kernel restart (SIGTERM).
    # SIGKILL force-kills bypass atexit; active_processes.json handles those orphans.
    try:
        import atexit as _atexit
        _proc_ref = runner.process
        def _terminate_subprocess(_p=_proc_ref):
            try:
                if _p.poll() is None:
                    _p.terminate()
            except Exception:
                pass
        _atexit.register(_terminate_subprocess)
    except Exception:
        pass

    if monitor:
        # Step 5: external watcher — MplMonitor.for_run_info() polls callback.txt
        # and uses the parent optimizer for UV/XR/Score rendering.
        # No create_optimizer_from_job() needed (eliminates #117/#119 divergence).
        if debug:
            import molass_legacy.Optimizer.MplMonitor
            reload(molass_legacy.Optimizer.MplMonitor)
        from molass_legacy.Optimizer.MplMonitor import MplMonitor
        mon = MplMonitor.for_run_info(
            run_info, niter=niter,
            max_trials=max_trials,
            function_code=function_code,
            clear_jobs=False,
        )
        mon.dsets = dsets
        mon.seed = seed                     # the later trials of the monitor count up from it
        mon.monitor_optimizer = None
        mon.input_folder = _original_in_folder
        from molass.PlotUtils.AnomalyBands import get_anomaly_mask_from_ssd
        _jv, _mask = get_anomaly_mask_from_ssd(decomposition.ssd)
        if _jv is not None:
            mon.anomaly_jv = _jv
            mon.anomaly_mask = _mask
        mon.create_dashboard()
        mon.show()
        mon.start_watching()
        run_info.monitor = mon

    # Unlike the in-process path (which calls _run_in_process() synchronously
    # when async_=False), BackRunner.run() above always launches the subprocess
    # without blocking. Mirror the in-process contract here: async_=False must
    # block until the run completes before returning (molass-library#255).
    if not async_:
        run_info.wait(timeout=0)

    return run_info
