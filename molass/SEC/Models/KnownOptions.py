"""
    SEC.Models.KnownOptions
    =======================

    The options ``upgrade(model, ...)`` understands, per model, and the report of any other name (molass-library#464):
    a misspelt option used to be ignored without a word, and the result looked valid.

    The lists are static copies of the names the model code reads from ``**kwargs``;
    ``tests/specific/300_SEC_Models/test_100_edm_unknown_options_464.py`` scans the sources and fails when a name is
    read there that is not listed here, so a new option must be added to this table.
"""
import difflib
import warnings

COMMON = frozenset({'rgcurve', 'model_params', 'match_curves', 'debug'})
"""Passed by ``Decomposition.upgrade()`` itself."""

INTERNAL = frozenset({'preserve_ratios', 'decomposition', 'fronting_flags'})
"""Accepted but not offered: set by the model code itself."""

OPTIONS = {
    'edm': frozenset({
        'fronting', 'tailing_b', 'refine_per_component', 'suppress_positive_b_warning',
        'proportions_weight', 'proportions_target', 'proportions_tolerance',
        'position_anchor_scale', 'a_order_penalty_scale', 'e_bounds', 'a_bounds', 'b_bounds', 'b_max', 'cinj_min',
        'shared_e', 'shared_column', 't0_restarts',
    }),
    'sdm': frozenset({
        'pore_dist', 'poresize_bounds', 'use_guinier_rgs', 'moment_refine', 'include_M3', 'M1_weight', 'M2_weight', 'M3_weight',
        'N0', 'N0_bounds', 'progress',
    }),
    'lkm': frozenset({'t_inj'}),
    'grm': frozenset({'R_p', 'D_eff', 'eps_p', 'eps'}),
}


def known_options(model):
    """All names accepted by ``upgrade(model, ...)``, including the common and the internal ones."""
    return OPTIONS[model.lower()] | COMMON | INTERNAL


def warn_unknown_options(model, kwargs, stacklevel=4):
    """One ``UserWarning`` naming the options of ``kwargs`` that ``upgrade(model)`` does not know, with a did-you-mean hint."""
    model = model.lower()
    if model not in OPTIONS:
        return
    known = known_options(model)
    unknown = sorted(set(kwargs) - known)
    if not unknown:
        return
    offered = sorted(OPTIONS[model])
    hints = []
    for name in unknown:
        close = difflib.get_close_matches(name, sorted(known - INTERNAL), n=1)
        hints.append(f"{name!r}" + (f" (did you mean {close[0]!r}?)" if close else ""))
    warnings.warn(f"upgrade({model!r}) received unrecognized options and ignores them: " + ", ".join(hints) + ". Known options: "
                  + (", ".join(offered) if offered else "none besides debug, rgcurve, model_params, match_curves") + ".",
                  UserWarning, stacklevel=stacklevel)
