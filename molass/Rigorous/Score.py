"""
molass.Rigorous.InitialScore

Evaluate the rigorous objective function **once** at initial parameters,
returning SV, score breakdown, and a PeakEditor-like visual — without
running full BH/NS optimization.

Usage
-----
::

    result = decomp.score(trimmed_ssd=trimmed)
    print(f"SV = {result.sv:.2f}")
    result.plot(title="Auto EGH initial score")
    result.print_summary()
    for d in result.diagnose():
        print(f"[{d.status}] {d.score}: {d.reason}")

Copyright (c) 2026, SAXS Team, KEK-PF
"""
from __future__ import annotations

import io
import os
import threading
import warnings
from contextlib import redirect_stdout, redirect_stderr, ExitStack
from dataclasses import dataclass, field
from importlib import reload

_INTERACTIVE_MPL_BACKENDS = (
    'tkagg', 'qtagg', 'qt5agg', 'qt4agg', 'wxagg', 'gtk3agg', 'gtk4agg', 'macosx',
)


def _warn_if_background_thread(context):
    """Warn when *context* runs off the main thread with an interactive matplotlib backend.

    ``score()``'s optimizer construction and ``Score.plot()``'s
    ``objective_func(..., plot=True)`` mutate matplotlib/Tk artists, which must
    happen on the main thread. Calling either from a background thread while an
    interactive backend (e.g. TkAgg) is active can crash the whole process
    (``Tcl_AsyncDelete: async handler deleted by the wrong thread``) instead of
    raising a catchable exception (molass-library#252).
    """
    if threading.current_thread() is threading.main_thread():
        return
    try:
        import matplotlib
        backend = matplotlib.get_backend().lower()
    except Exception:
        return
    if any(b in backend for b in _INTERACTIVE_MPL_BACKENDS):
        warnings.warn(
            f"{context} was called from a background thread while an interactive "
            f"matplotlib backend ({matplotlib.get_backend()!r}) is active. This can crash "
            f"the whole process rather than raise a catchable exception. Call it from the "
            f"main thread instead (e.g. via a Tk 'after' callback).",
            UserWarning, stacklevel=3,
        )


SV_SATURATION_FV = 3.0       # SV = -200 / (1 + exp(-1.5 fv)) + 100 is within 2.2 of -100 for fv above this
SCORE_ELEVATION = 3          # ``positive_elevate`` of FvSynthesizer.synthesize in BasicOptimizer


class Score:
    """Result of a single rigorous objective evaluation.

    ``sv`` saturates: ``SV = -200 / (1 + exp(-1.5 fv)) + 100`` is -100.00 (to two decimals) for every ``fv`` above about 7.5, so a start with
    ``fv`` = 731 and one with ``fv`` = 8 print the same (``sv_saturated`` is ``True`` above fv = 3). ``valid`` is ``False`` (with a ``reason``)
    when the objective function returned its bad-parameters value instead of a score. :meth:`explain` says which major score dominates ``fv``.

    Produced by :meth:`~molass.LowRank.Decomposition.Decomposition.score`
    and :meth:`~molass.Rigorous.RunInfo.RunInfo.score`.

    ``Score`` bundles two things with different lifecycles: a plain numeric
    result (``fv``, ``sv``, ``breakdown``, ``params``) and a reference to the
    (possibly heavyweight, possibly live) optimizer that produced it. The
    numeric part is safe to store, log, or compare over time; ``optimizer`` is
    not -- it may be a disposable one-shot evaluator (from ``decomp.score()``)
    or a live, run-attached instance (from ``run_info.score()``), and touching
    it from a background thread is unsafe (see :func:`_warn_if_background_thread`).
    Use :meth:`snapshot` to get just the safe, comparable part when you don't
    need ``.plot()``/``.optimizer`` (e.g. for a score-history list).

    Attributes
    ----------
    fv : float
        Raw objective value (lower is better).
    sv : float
        Score value on the 0–100 scale (higher is better).
    breakdown : dict
        ``{'fv': float, 'scores': {name: value, ...}}`` — same structure
        as :meth:`~molass.Rigorous.RunInfo.RunInfo.get_score_breakdown`.
    optimizer : legacy optimizer object
        Fully constructed and prepared at ``params``. Needed by :meth:`plot`;
        also handed off by callers that continue optimizing from here (e.g.
        :func:`~molass.Rigorous.RecipeRunner.create_optimizer_from_recipe`).
    params : ndarray
        Physical parameter vector used for the evaluation. Named ``params``
        (not ``init_params``) because it isn't always an initial guess --
        :meth:`~molass.Rigorous.RunInfo.RunInfo.score` uses it for the
        *optimized* parameters. ``.init_params`` remains as a deprecated alias.
    source : str or None
        Which producer created this score -- ``'decomp'`` (from
        ``Decomposition.score()``, current/pre-optimization parameters) or
        ``'rigorous'`` (from ``RunInfo.score()``, best optimized parameters).
        ``None`` if not specified by the caller.
    """

    def __init__(self, fv, sv, breakdown, optimizer, params=None, source=None, init_params=None, valid=True, reason=None):
        if params is None:
            params = init_params
        self.fv = fv
        self.sv = sv
        self.breakdown = breakdown
        self.optimizer = optimizer
        self.params = params
        self.source = source
        self.valid = valid
        self.reason = reason

    @property
    def sv_saturated(self):
        """``True`` when ``fv`` is above ``SV_SATURATION_FV`` (3): ``SV`` is then within about 2 of its floor -100 and no longer tells a poor
        start from a hopeless one (fv = 5 and fv = 731 both print ``SV -100.00``); compare ``fv`` and use :meth:`explain`."""
        return bool(self.fv is not None and self.fv > SV_SATURATION_FV)

    def explain(self):
        """Where the objective value comes from, as a dict (molass-library#407).

        The objective is ``fv = 0.8 sqrt(sum_i w_i (s_i + 3)^2) + 0.2 std(s + 3) - 3 + penalties`` over the major scores ``s_i`` (negative
        values are clamped to 0 after the shift; the weights are those of ``molass_legacy.Optimizer.FvSynthesizer``). Returns ``valid`` and
        ``reason`` (``valid`` is ``False`` for the bad-parameters value of the legacy optimizer), ``fv``, ``sv``, ``sv_saturated``, ``terms`` (a
        list of ``name``, ``value``, ``weight``, ``share``: the share of ``sum_i w_i (s_i + 3)^2`` each major score has), ``dominant`` (the
        name of the largest term), ``penalties`` (``fv`` minus the synthesized major scores: the penalty terms and constraint penalties) and
        ``text`` (a short sentence).
        """
        import numpy as np
        from molass_legacy.Optimizer.FvSynthesizer import VALUE_WEIGHTS7, VALUE_WEIGHTS8, MEAN_WEIGHT, STDEV_WEIGHT
        scores = (self.breakdown or {}).get('scores', {})
        names, values = list(scores), np.array(list(scores.values()), dtype=float)
        out = dict(valid=self.valid, reason=self.reason, fv=self.fv, sv=self.sv, sv_saturated=self.sv_saturated,
                   terms=[], dominant=None, penalties=None)
        if self.valid and len(values) in (7, 8):
            weights = np.array(VALUE_WEIGHTS7 if len(values) == 7 else VALUE_WEIGHTS8)
            shifted = np.maximum(values + SCORE_ELEVATION, 0)
            parts = weights * shifted ** 2
            total = float(parts.sum())
            synthesized = MEAN_WEIGHT * np.sqrt(total) + STDEV_WEIGHT * np.std(shifted) - SCORE_ELEVATION
            out['terms'] = [dict(name=n, value=float(v), weight=float(w), share=(float(p) / total if total > 0 else 0.0))
                            for n, v, w, p in zip(names, values, weights, parts)]
            out['dominant'] = names[int(np.argmax(parts))]
            out['penalties'] = float(self.fv - synthesized)
        if not self.valid:
            out['text'] = f"invalid evaluation: {self.reason}"
        else:
            dominant = out['dominant']
            share = max((t['share'] for t in out['terms']), default=0.0)
            out['text'] = (f"fv = {self.fv:.4g}" + (f"; the largest term is {dominant} ({share:.0%} of the weighted squares)" if dominant else "")
                           + (("; penalties add " + format(out['penalties'], '+.3g')) if out['penalties'] is not None and abs(out['penalties']) > 1e-9 else "")
                           + (f"; SV is saturated (fv > {SV_SATURATION_FV:g}): compare fv, not SV" if self.sv_saturated else ""))
        return out

    @property
    def init_params(self):
        """Deprecated alias for :attr:`params`. Use ``.params`` instead."""
        warnings.warn(
            "Score.init_params is deprecated (the name is misleading when the "
            "score reflects optimized, not initial, parameters). Use .params instead.",
            DeprecationWarning, stacklevel=2,
        )
        return self.params

    def snapshot(self):
        """Return a plain, optimizer-free snapshot of this score.

        Safe to store in a list/DataFrame, compare, diff, or pickle -- unlike
        ``Score`` itself, which carries a reference to the (possibly live,
        possibly heavyweight) optimizer that produced it.

        Returns
        -------
        ScoreSnapshot
        """
        return ScoreSnapshot(
            fv=self.fv, sv=self.sv, breakdown=self.breakdown,
            params=self.params, source=self.source, valid=self.valid, reason=self.reason,
        )

    # ------------------------------------------------------------------
    # Visual
    # ------------------------------------------------------------------

    def plot(self, title=None):
        """Produce the 3-panel UV/XR/scores figure (like PeakEditor's final plot).

        The three panels show:

        * Left: UV elution decomposition (data vs modelled components)
        * Centre: XR elution decomposition (data vs modelled components)
        * Right: objective function score components (bar chart)

        Parameters
        ----------
        title : str, optional
            Figure suptitle.  Defaults to ``"Initial score — SV=<value>"``.

        .. warning::
            **Thread safety**: this mutates matplotlib/Tk artists and is not
            safe to call from a background thread while an interactive
            backend (e.g. ``TkAgg``) is active — see :meth:`Decomposition.score`.

        Returns
        -------
        PlotResult
            A :class:`~molass.PlotUtils.PlotResult.PlotResult` with ``.fig``
            and ``.axes`` attributes.  Returning ``PlotResult`` (not a raw
            ``Figure``) avoids the double-display that occurs in Jupyter when
            a function both creates a figure and returns it.
        """
        _warn_if_background_thread("Score.plot()")
        import matplotlib.pyplot as plt
        from molass_legacy.Optimizer.JobStatePlot import plot_objective_func
        from molass.PlotUtils.PlotResult import PlotResult

        fig, axes = plt.subplots(ncols=3, figsize=(18, 4.5))
        ax1, ax2, ax3 = axes
        axt = ax2.twinx()
        axt.grid(False)
        axis_info = (fig, (ax1, ax2, ax3, axt))

        _title = title or f"Initial score — SV={self.sv:.2f}"
        fig.suptitle(_title, fontsize=13)

        # plot_objective_func evaluates objective_func(params, plot=True) internally
        self.optimizer.objective_func(self.params, plot=True, axis_info=axis_info)
        fig.tight_layout()
        return PlotResult(fig, axes)

    # ------------------------------------------------------------------
    # Score analysis
    # ------------------------------------------------------------------

    def diagnose(self, breakdown=None):
        """Map score values to physical interpretations.

        Delegates to the same rules as
        :meth:`~molass.Rigorous.RunInfo.RunInfo.diagnose`.

        Parameters
        ----------
        breakdown : dict, optional
            If None (default), uses ``self.breakdown``.

        Returns
        -------
        list of Diagnosis namedtuples
            Each has ``score``, ``status``, ``reason``, ``suggestion``.
        """
        from molass.Rigorous.RunInfo import RunInfo
        # Minimal proxy: diagnose() only uses self when breakdown is None
        # (to call get_score_breakdown() from disk).  By passing breakdown
        # directly we avoid any disk access.
        _proxy = object.__new__(RunInfo)
        if breakdown is None:
            breakdown = self.breakdown
        return RunInfo.diagnose(_proxy, breakdown=breakdown)

    def print_summary(self):
        """Print SV, breakdown table, and diagnosis to stdout."""
        source_suffix = f"  [source={self.source}]" if self.source else ""
        print(f"SV = {self.sv:.2f}  (fv = {self.fv:.4f}){source_suffix}")
        if not self.valid:
            print(f"INVALID: {self.reason}")
        elif self.sv_saturated:
            print(f"SV is saturated (fv > {SV_SATURATION_FV:g}); see Score.explain() for what dominates fv")
        print("\nScore breakdown:")
        for k, v in self.breakdown['scores'].items():
            print(f"  {k:35s}: {v:+.4f}")
        print("\nDiagnosis:")
        for d in self.diagnose():
            print(f"  [{d.status:7s}] {d.score:35s}: {d.reason}")

    def __repr__(self):
        src = f", source={self.source!r}" if self.source else ""
        return f"Score(sv={self.sv:.2f}, fv={self.fv:.4f}{src})"


@dataclass(frozen=True)
class ScoreSnapshot:
    """Plain, optimizer-free snapshot of a :class:`Score`.

    Produced by :meth:`Score.snapshot`. Holds only comparable/loggable data
    (numbers, a dict, a params array, a source label) -- no reference to any
    optimizer, so it's safe to store in a list/DataFrame for a score-history,
    compare across runs, or pickle.
    """
    fv: float
    sv: float
    breakdown: dict
    params: object
    source: str | None = field(default=None)
    valid: bool = True
    reason: str | None = None

    def __repr__(self):
        src = f", source={self.source!r}" if self.source else ""
        return f"ScoreSnapshot(sv={self.sv:.2f}, fv={self.fv:.4f}{src})"


# ---------------------------------------------------------------------------
# Implementation
# ---------------------------------------------------------------------------

BAD_PARAMS_RETURN = 1e8       # the value the legacy objective functions return for parameters they cannot evaluate


def unpack_objective_result(result):
    """``(fv, score_array, valid, reason)`` from what ``objective_func(..., return_full=True)`` returned.

    A parameter vector the objective function cannot evaluate (out of bounds, an invalid model) comes back as the bad-parameters value
    ``BAD_PARAMS_RETURN`` = 1e8, a bare number or a pair with no scores; ``valid`` is then ``False`` and ``reason`` says so (molass-library#407),
    instead of an ``SV`` of -100 that looks like any other poor start. A non-finite ``fv`` is invalid too.
    """
    import numpy as np
    try:
        fv = float(result[0])
        score_array = np.asarray(result[1], dtype=float)
    except (TypeError, IndexError, ValueError):
        fv, score_array = float(np.ravel(result)[0]), np.zeros(0)
    if fv >= BAD_PARAMS_RETURN:
        return fv, score_array, False, (f"the objective function returned the bad-parameters value {BAD_PARAMS_RETURN:g}: the parameters are out of "
                                         "bounds or describe a model it cannot evaluate (SV -100 here says nothing about how poor the fit is)")
    if not np.isfinite(fv):
        return fv, score_array, False, "the objective value is not finite (NaN or inf): the parameters produced an invalid evaluation"
    return fv, score_array, True, None


def make_score_impl(decomposition, trimmed_ssd=None,
                    analysis_folder=None, function_code=None,
                    debug=False, progress_cb=None, params=None):
    """Set up the rigorous optimizer, evaluate the objective once, return Score.

    This mirrors the setup phase of
    :func:`~molass.Rigorous.RigorousImplement.make_rigorous_decomposition_impl`
    but stops immediately after ``optimizer.prepare_for_optimization(init_params)``
    and evaluates the objective function once instead of running BH/NS.

    A temporary folder is used when ``analysis_folder`` is None (cleaned up
    after the call).

    Parameters
    ----------
    decomposition : Decomposition
        The decomposition the optimizer is built from. For the result of a rigorous run this is the one the
        run started from (the data sets and baselines depend on it).
    trimmed_ssd : SecSaxsData, optional
        Trimmed (uncorrected) SSD.  Recommended (Pattern B).
    analysis_folder : str, optional
        Where to write optimizer setup files.  Defaults to a temp folder.
    function_code : str, optional
        Override auto-detected function code.
    debug : bool, optional
    params : array-like, optional
        Parameter vector to evaluate instead of the one derived from ``decomposition``
        (molass-library#394). A vector of the wrong length raises ``ValueError``.
    """
    import numpy as np
    import tempfile, shutil

    # Use a temp dir when no folder is provided — everything is in-process,
    # so the disk writes (rg-curve, .npy exports) are just a setup artefact
    # that we clean up immediately.
    _tmp_dir = None
    if analysis_folder is None:
        _tmp_dir = tempfile.mkdtemp(prefix="molass_score_initial_")
        analysis_folder = _tmp_dir

    try:
        return _make_initial_score_core(
            decomposition, trimmed_ssd=trimmed_ssd,
            analysis_folder=analysis_folder,
            function_code=function_code, debug=debug,
            progress_cb=progress_cb, params=params,
        )
    finally:
        if _tmp_dir is not None:
            try:
                shutil.rmtree(_tmp_dir, ignore_errors=True)
            except Exception:
                pass


def _make_initial_score_core(decomposition, trimmed_ssd, analysis_folder,
                              function_code, debug, progress_cb=None, params=None):
    """Inner implementation (analysis_folder is always provided)."""
    import numpy as np
    from molass.Rigorous.RigorousImplement import _apply_anomaly_interpolation

    def _report(phase):
        if progress_cb is not None:
            progress_cb(phase)

    if debug:
        import molass.Rigorous.LegacyBridgeUtils
        reload(molass.Rigorous.LegacyBridgeUtils)
        import molass.Rigorous.FunctionCodeUtils
        reload(molass.Rigorous.FunctionCodeUtils)
    from molass.Rigorous.LegacyBridgeUtils import (
        prepare_rigorous_folders,
        make_dsets_from_decomposition,
        make_basecurves_from_decomposition,
        construct_legacy_optimizer,
    )

    # Pattern A warning — same as in make_rigorous_decomposition_impl
    if trimmed_ssd is None and getattr(decomposition.ssd, 'corrected', False):
        warnings.warn(
            "score_initial() is running on corrected data (Pattern A). "
            "Pass trimmed_ssd=<your trimmed SSD> (Pattern B) for a more accurate baseline evaluation.",
            UserWarning, stacklevel=4,
        )

    # Apply anomaly interpolation if present
    if trimmed_ssd is not None:
        trimmed_ssd = _apply_anomaly_interpolation(
            trimmed_ssd, corrected_ssd=decomposition.ssd
        )

    # Suppress verbose legacy output
    _stack = ExitStack()
    if not debug:
        from molass.Global.Quiet import quiet_legacy
        # Discards the legacy output; warnings meant for the user are shown when the block is left (#404).
        _stack.enter_context(quiet_legacy())

    # Capture original in_folder before prepare_rigorous_folders overwrites it
    from molass_legacy.SerialAnalyzer.DataUtils import get_in_folder as _get_in_folder_raw
    _original_in_folder = _get_in_folder_raw()

    with _stack:
        _report("Computing Rg curve")
        dsets, basecurves, baseparams, exported = prepare_rigorous_folders(
            decomposition, decomposition.get_rg_curve(progress_cb=progress_cb),
            analysis_folder=analysis_folder,
            data_ssd=trimmed_ssd, debug=debug,
            progress_cb=_report,
        )

        data_ssd = trimmed_ssd if trimmed_ssd is not None else decomposition.ssd

        from molass_legacy.SecSaxs.DataTreatment import DataTreatment
        treat = DataTreatment(
            route="v2", trimming=2, correction=1, unified_baseline_type=1
        )
        treat.save()

        if exported:
            from molass.Rigorous.RigorousImplement import _set_identity_restrict_lists
            _set_identity_restrict_lists(data_ssd)
        else:
            from molass.Rigorous.LegacyBridgeUtils import update_legacy_trimming_settings
            update_legacy_trimming_settings(decomposition.ssd)

        spectral_vectors = data_ssd.get_spectral_vectors()
        model = decomposition.xr_ccurves[0].model
        num_components = decomposition.num_components


        if function_code is None:
            from molass.Rigorous.FunctionCodeUtils import detect_function_code
            function_code = detect_function_code(decomposition)

        _report("Constructing optimizer")
        from molass.Rigorous.FrontingPolicy import resolve_fronting
        optimizer = construct_legacy_optimizer(
            dsets, basecurves, spectral_vectors,
            num_components=num_components, model=model,
            method='BH',  # method only affects optimizer setup, not objective_func
            function_code=function_code, debug=debug,
            fronting=resolve_fronting(decomposition, None),
        )
        optimizer.set_xr_only(not data_ssd.has_uv())

        from molass_legacy.Optimizer.Scripting import set_optimizer_settings
        set_optimizer_settings(
            num_components=num_components, model=model, method='BH'
        )

        init_params = decomposition.make_rigorous_initparams(baseparams)
        # Parameters given by the caller (the optimized ones of a rigorous job) are evaluated instead of the ones
        # re-derived from the component curves, which carry only part of them (molass-library#394).
        # The optimizer is first prepared at the derived start parameters, as a run does: part of its state
        # (e.g. the UV low-rank residual) is fixed by the first call, and fixing it at the optimized parameters
        # gives another objective value than the run had.
        stored_params = params
        optimizer.prepare_for_optimization(init_params)
        if stored_params is not None:
            if len(stored_params) != len(init_params):
                raise ValueError(
                    f"The stored optimized parameters have {len(stored_params)} entries but the optimizer "
                    f"expects {len(init_params)}: the result was optimized with another model, component "
                    "count or function_code than this one (function_code=%r). Pass the function_code of the "
                    "run, or score(use_stored_params=False) to evaluate the component curves instead."
                    % (function_code,))
            init_params = np.array(stored_params, dtype=float)
            optimizer.prepare_for_optimization(init_params)

    _report("Evaluating objective function")
    # Evaluate objective once (outside suppression so exceptions are visible)
    result_full = optimizer.objective_func(init_params, return_full=True)
    fv, score_array, valid, reason = unpack_objective_result(result_full)
    names = optimizer.get_score_names()
    scores = {name: float(val) for name, val in zip(names, score_array)}
    breakdown = {'fv': fv, 'scores': scores}

    from molass.Rigorous.CurrentStateUtils import fv_to_sv
    sv = float(fv_to_sv(fv))

    return Score(
        fv=fv, sv=sv, breakdown=breakdown,
        optimizer=optimizer, params=init_params,
        source='rigorous' if stored_params is not None else 'decomp',
        valid=valid, reason=reason,
    )


# Backward compatibility
make_initial_score_impl = make_score_impl
InitialScoreResult = Score
