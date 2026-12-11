"""
    LowRank.RankEstimator.py

    This module contains functions used to estimate the rank.
"""

RANK2_SCD_LIMIT = 5.0
class EcurveProxyCds:
    """
    A proxy class for Ecurve used in ConcDepend.
    Originally from molass_legacy.Baseline.LpmInspect.

    Attributes
    ----------
    e_curve : Curve
        The e-curve object.
    x : array-like
        The x-values of the e-curve.
    y : array-like
        The y-values of the e-curve.
    max_y : float
        The maximum y-value of the e-curve.
    spline : UnivariateSpline
        The spline representation of the e-curve.
    j_slice : slice
        The slice for the j-axis.
    peak_info : list of tuples
        List of (start, middle, end) tuples for each peak.
    """
    def __init__(self, decomposition, j_slice):
        """
        Initialize the proxy with a decomposition object and a slice for the j-axis.
        Parameters
        ----------
        decomposition : DecompositionProxy
            The decomposition data proxy object.
        j_slice : slice
            The slice for the j-axis.
        """
        e_curve = decomposition.xr_icurve
        self.e_curve = e_curve
        self.x = e_curve.x
        self.y = e_curve.y
        self.max_y = e_curve.get_max_y()      # not e_curve.max_y: that stays None until the maximum has been looked up (#452)
        self.spline = e_curve.get_spline()
        self.j_slice = j_slice
        paired_ranges = decomposition.get_pairedranges()
        peak_info = []
        component_indices = []
        for i, pr in enumerate(paired_ranges):
            component_indices.append(i if getattr(pr, 'component_index', None) is None else pr.component_index)
            if len(pr.ranges) == 1:
                range_ = pr.ranges[0]
                middle = (range_[0] + range_[1]) // 2
                peak_info.append((range_[0], middle, range_[1]))
            else:
                peak_info.append([*pr.ranges[0], pr.ranges[1][1]])
        self.peak_info = peak_info
        self.component_indices = component_indices      # the component of each peak_info entry (#453)

def compute_scds_impl(decomposition, **kwargs):
    """
    Compute the SCDs (Score of Concentration Dependence) for a given decomposition.

    Task: Verify the precision of the SCDs.

    Parameters
    ----------
    decomposition : DecompositionProxy
        The decomposition data proxy object.
    kwargs : dict, optional
        Additional keyword arguments for debugging.

    Returns
    -------
    list of float
        The computed SCD values, one per component. A component of a small area proportion is not evaluated (as in the
        analysis of Yonezawa et al. 2023, where minor peaks and shoulders are taken as rank 1): its value is ``nan``,
        which :func:`scd_to_rank` converts to rank 1 (#453).
    """
    debug = kwargs.get('debug', False)
    if debug:
        from importlib import reload
        import molass.Backward.RgDiffRatios
        reload(molass.Backward.RgDiffRatios)
    from molass.Backward.RgDiffRatios import RgDiffRatios
    from molass_legacy.Conc.ConcDepend import ConcDepend
    ecurve_for_cds = EcurveProxyCds(decomposition, slice(None, None))   # jslice

    xr = decomposition.ssd.xr
    cd = ConcDepend(xr.qv, xr.M, xr.E, ecurve_for_cds)
    rdr = RgDiffRatios(decomposition)
    rdr_hints = rdr.get_rank_hints()
    cds_list = cd.compute_judge_info(rdr_hints)
    if debug:
        print(f"cds_list: {cds_list}")
    n = decomposition.num_components
    if len(cds_list) == n and len(ecurve_for_cds.component_indices) == n:
        return [pair[1] for pair in cds_list]
    # fewer values than components: place each value at its component (the middle of its peak_info entry is the top_x of the pair)
    scds = [float('nan')] * n
    component_of = {entry[1]: k for entry, k in zip(ecurve_for_cds.peak_info, ecurve_for_cds.component_indices)}
    for top_x, scd in cds_list:
        k = component_of.get(top_x)
        if k is not None and k < n:
            scds[k] = scd
    return scds

def scd_to_rank(scd):
    """
    Convert a single SCD value to a rank.
    
    Parameters
    ----------
    scd : float
        The SCD value to convert; ``nan`` (a component that was not evaluated) gives rank 1.

    Returns
    -------
    int
        The estimated rank (1 or 2).
    """
    rank = 2 if scd >= RANK2_SCD_LIMIT else 1      # nan >= limit is False: rank 1
    return rank