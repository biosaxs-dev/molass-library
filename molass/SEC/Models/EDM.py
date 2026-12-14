"""
SEC.Models.EDM.py
"""
import difflib
import warnings

KNOWN_OPTIONS = frozenset({
    # from upgrade() itself
    'rgcurve', 'model_params', 'match_curves', 'debug',
    # EDM and its optimizers
    'fronting', 'fronting_flags', 'tailing_b', 'refine_per_component', 'suppress_positive_b_warning',
    'proportions_weight', 'proportions_target', 'proportions_tolerance',
    'position_anchor_scale', 'a_order_penalty_scale', 'e_bounds', 'a_bounds', 'b_bounds', 'b_max', 'cinj_min',
    'shared_e', 'shared_column', 't0_restarts',
})
"""The options ``upgrade('edm', ...)`` understands; any other name is reported (molass-library#464)."""


def _warn_unknown_options(kwargs, stacklevel=4):
    unknown = sorted(set(kwargs) - KNOWN_OPTIONS)
    if not unknown:
        return
    hints = []
    for name in unknown:
        close = difflib.get_close_matches(name, sorted(KNOWN_OPTIONS), n=1)
        hints.append(f"{name!r}" + (f" (did you mean {close[0]!r}?)" if close else ""))
    warnings.warn("upgrade('edm') received unrecognized options and ignores them: " + ", ".join(hints) +
                  ". Known options: " + ", ".join(sorted(KNOWN_OPTIONS - {'rgcurve', 'model_params', 'match_curves', 'debug', 'fronting_flags'})) + ".",
                  UserWarning, stacklevel=stacklevel)


class EDM:
    """
    Equilibrium Dispersive Model (EDM) for SEC data analysis.

    Always uses the constrained/shared-column parameterisation
    (``shared_column=True``, enforced in
    ``EdmOptimizer.optimize_edm_xr_decomposition``); the older
    unconstrained ("free") EDM has been removed.
    """
    def __init__(self, **kwargs):
        """ Initialize the EDM model with given parameters.

        Parameters
        ----------
        kwargs : dict
            Additional parameters for the EDM model.
        """
        self.kwargs = kwargs

    def optimize_decomposition(self, decomposition, **kwargs):
        """ Optimize the given decomposition using the EDM model.

        Parameters
        ----------
        decomposition : Decomposition
            The initial decomposition to be optimized.
        kwargs : dict
            Additional parameters for the optimization process.
        Returns
        -------
        Decomposition
            The optimized decomposition.
        """
        debug = kwargs.get('debug', False)
        # Merge constructor kwargs (shared_column=True, defaulted by
        # ModelFactory) with call-time kwargs; call-time values take precedence.
        merged = {**self.kwargs, **kwargs}
        kwargs = merged
        _warn_unknown_options(kwargs)
        if debug:
            from importlib import reload
            import molass.SEC.Models.EdmEstimator
            reload(molass.SEC.Models.EdmEstimator)
            import molass.SEC.Models.EdmOptimizer
            reload(molass.SEC.Models.EdmOptimizer)
            import molass.SEC.Models.UvOptimizer
            reload(molass.SEC.Models.UvOptimizer)
        from molass.SEC.Models.EdmEstimator import estimate_edm_init_params
        from molass.SEC.Models.EdmOptimizer import optimize_edm_xr_decomposition, refine_edm_per_component, resolve_proportions_target
        from molass.SEC.Models.UvOptimizer import optimize_uv_decomposition

        # Soft prior on the area shares, used by both XR passes: on by default when the analyst stated proportions
        # (tolerance in share points, LowRank/Stance.py), otherwise opt-in with proportions_weight + proportions_target.
        from molass.LowRank.Stance import resolve_prior, check_upgrade
        prior_on = resolve_prior(decomposition, kwargs)
        target = resolve_proportions_target(kwargs)
        if target is not None:
            kwargs['proportions_target'] = target

        # Which components may front, i.e. have b < 0 (molass-library#350). The others get b >= 0 in both
        # passes below and in the rigorous stage (recipe 'fronting'). 'fronting' is accepted as an option of
        # upgrade('EDM'): 'auto' (default, from the quick EGH fit), 'allow', 'forbid', 'legacy' or one bool
        # per component.
        from molass.Rigorous.FrontingPolicy import resolve_fronting
        fronting_flags = resolve_fronting(decomposition, kwargs.pop('fronting', None), target_model='edm')
        kwargs['fronting_flags'] = fronting_flags

        init_params = estimate_edm_init_params(decomposition, **kwargs)
        # Pass 1 (heavy): full shared-column optimisation — finds (t0, u, e, Dz, a, b, cinj).
        new_xr_ccurves = optimize_edm_xr_decomposition(decomposition, init_params, **kwargs)
        # Pass 2 (lighter): fix shared column (t0, u, e, Dz), refine per-component (a, b, cinj).
        # b bounds: n_comp < 4 → b ≤ Pass-1 value per component; n_comp >= 4 → hard b ≤ 0.
        # The n_comp >= 4 cap prevents EDM overflow without restricting 2/3-component systems.
        # Validated cross-sample (SAMPLE1–4): SAMPLE4 SV -83→+79, SAMPLE2/3 fv dramatically better,
        # SAMPLE1 neutral (−0.05 SV). Opt-out via refine_per_component=False.
        if kwargs.get('refine_per_component', True):
            x, y = decomposition.xr_icurve.get_xy()
            new_xr_ccurves = refine_edm_per_component(new_xr_ccurves, x, y, **kwargs)
        if decomposition.uv is None:
            new_uv_ccurves = None
        else:
            new_uv_ccurves = optimize_uv_decomposition(decomposition, new_xr_ccurves, preserve_ratios=True, **kwargs)
        edm_decomposition = decomposition.copy_with_new_components(new_xr_ccurves, new_uv_ccurves)
        edm_decomposition.fronting_flags = fronting_flags
        check_upgrade(decomposition, edm_decomposition, prior_on)

        if debug:
            import matplotlib.pyplot as plt
            from molass.PlotUtils.DecompositionPlot import plot_elution_curve            
            fig, axes = plt.subplots(nrows=2, ncols=2, figsize=(12, 10))
            fig.suptitle('Optimization Debug Plots')
            plot_elution_curve(axes[0, 0], decomposition.uv_icurve, decomposition.uv_ccurves, title="EGH Elution Curves for UV", ylabel="Absorbance")
            plot_elution_curve(axes[0, 1], decomposition.xr_icurve, decomposition.xr_ccurves, title="EGH Elution Curves for XR", ylabel="Scattering Intensity")
            plot_elution_curve(axes[1, 0], edm_decomposition.uv_icurve, edm_decomposition.uv_ccurves, title="EDM Elution Curves for UV", ylabel="Absorbance")
            plot_elution_curve(axes[1, 1], edm_decomposition.xr_icurve, edm_decomposition.xr_ccurves, title="EDM Elution Curves for XR", ylabel="Scattering Intensity")
            fig.tight_layout()
        return edm_decomposition