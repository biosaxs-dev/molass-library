"""
    Rigorous.SeedRg
    ===============

    The Rg parameters of the start vector of a rigorous run. For a component of rank 2 the Guinier Rg of the profile is the Rg *after* the
    interparticle correction; the objective (``Guinier_deviation``) compares the optimizer's Rg parameters with the *observed*, uncorrected Rg curve
    (molass-library#472, molass-researcher experiments 83b, 83c, 92). ``MODE`` says which one is used as the start:

    ``'apparent'``   (the default since experiment 92) for a component of rank 2 the Guinier Rg at rank 1 (no interparticle correction); the other
                     components are unchanged. On the 11 held-out sets with a recommended rank 2 the start SV rose by a median of 0.44 (one set 2.0
                     lower; molass-researcher experiment 92);
    ``'corrected'``  ``decomposition.get_rgs()`` (the Guinier Rg at the ranks of the decomposition): the behavior before.
"""
import numpy as np

MODE = 'apparent'


def seed_rg_params(decomposition, mode=None):
    """The Rg parameters of the start vector, one per component, in the ``mode`` (default: ``MODE``)."""
    mode = MODE if mode is None else mode
    rgs = [float(v) for v in decomposition.get_rgs()]
    if mode == 'corrected':
        return rgs
    if mode != 'apparent':
        raise ValueError(f"mode must be 'corrected' or 'apparent', not {mode!r}")
    ranks = list(getattr(decomposition, 'xr_ranks', None) or [])
    if 2 not in ranks:
        return rgs
    with decomposition.using_ranks([1] * len(rgs)):
        apparent = [float(v) for v in decomposition.get_rgs()]
    return [apparent[k] if k < len(ranks) and ranks[k] == 2 and np.isfinite(apparent[k]) else rgs[k] for k in range(len(rgs))]
