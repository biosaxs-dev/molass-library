"""
Reports.ReportRange.py
"""
import numpy as np

MINOR_COMPONENT_MAX_PROP = 0.2

def make_v1report_ranges_impl(decomposition, ssd, mapped_curve, area_ratio, concentration_datatype, debug=False):
    """
    Make V1 report ranges from the decomposition and mapped curve.

    molass_legacy scheme:

    molass library scheme:
        decomp_result = Backward.DecompResultAdapter.adapted_decomp_result(...)

    Parameters
    ----------
    decomposition : Decomposition
        The decomposition object containing the components.
    ssd : SecSaxsData
        The SecSaxsData object containing the data.
    mapped_curve : ICurve
        The mapped curve used for decomposition.
    area_ratio : float
        The area ratio used for determining ranges.
    concentration_datatype : int
        The concentration data type (1 for X-ray measured data, else for UV measured data).
    debug : bool, optional
        If True, print debug information.

    Returns
    -------
    list of PairedRange
        The list of paired ranges for the components.
    """
    if debug:
        from importlib import reload
        import molass.Backward.DecompResultAdapter
        reload(molass.Backward.DecompResultAdapter)
        import molass_legacy.Decomposer.DecompUtils
        reload(molass_legacy.Decomposer.DecompUtils)
    from molass.Backward.DecompResultAdapter import adapted_decomp_result
    from molass_legacy.Decomposer.DecompUtils import make_range_info_impl 
    # task: concentration_datatype must have been be set before calling this function.

    decomp_result= adapted_decomp_result(decomposition, ssd, mapped_curve, debug=debug)
    if concentration_datatype == 1:     # Xray measured data
        opt_recs_ = decomp_result.opt_recs   # will not be used, currenctly
    else:
        opt_recs_ = decomp_result.opt_recs_uv

    control_info = decomp_result.get_range_edit_info()
    # print("editor_ranges=", control_info.editor_ranges)
    # print("select_matrix=", control_info.select_matrix)
    # print("top_x_list=", control_info.top_x_list)

    legacy_ranges = make_range_info_impl(opt_recs_, control_info)
    # print("legacy_ranges=", legacy_ranges)

    elm_recs = decomp_result.opt_recs
    elm_recs_uv = decomp_result.opt_recs_uv

    components = decomposition.get_xr_components()
    # components = decomposition.get_uv_components()

    if debug:
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots()
        for comp in components:
            icurve = comp.get_icurve()
            ax.plot(icurve.x, icurve.y, label=f'Component {comp.peak_index}')
        ax.set_xlabel('Frames')
        ax.set_ylabel('Intensity')
        ax.set_title('Components Elution Curves')
        ax.legend()
        fig.tight_layout()
        plt.show()

    ranges = []
    areas = []
    for comp in components:
        areas.append(comp.compute_area())
        ranges.append(comp.compute_range(area_ratio))

    area_proportions = np.array(areas)/np.sum(areas)
    if debug:
        print("area_proportions=", area_proportions)

    ret_ranges = []
    if len(legacy_ranges) == len(components):
        pairs = list(zip(range(len(components)), range(len(legacy_ranges))))
    else:
        # The legacy result drops the elements of a small area proportion (remove_unwanted_elements), so there are fewer
        # legacy ranges than components; a pairing by index ties the ranges to the wrong components and drops the last
        # components (#453). Pair each legacy range with the nearest component peak instead.
        pairs, used = [], set()
        for j, legacy_range in enumerate(legacy_ranges):
            top_x = legacy_range[0].top_x
            candidates = [k for k in range(len(components)) if k not in used]
            if not candidates:
                break
            k = min(candidates, key=lambda k: abs(components[k].peak_index - top_x))
            used.add(k)
            pairs.append((k, j))
        pairs.sort()
    for k, j in pairs:
        comp, range_, prop, legacy_range = components[k], ranges[k], area_proportions[k], legacy_ranges[j]
        minor = prop < MINOR_COMPONENT_MAX_PROP
        elm_recs = legacy_range[0].elm_recs     #  legacy_range[0] is a PeakInfo
        paired_range = comp.make_paired_range(range_, minor=minor, elm_recs=elm_recs, debug=debug)
        paired_range.component_index = k        # the components without a range are not evaluated (see compute_scds)
        ret_ranges.append(paired_range)

    if debug:
        from importlib import reload
        import molass_legacy.Decomposer.UnifiedDecompResultTest
        reload(molass_legacy.Decomposer.UnifiedDecompResultTest)
        from molass_legacy.Decomposer.UnifiedDecompResultTest import plot_decomp_results
        editor_ranges = []
        for prange in ret_ranges:
            editor_ranges.append(prange.get_fromto_list())
        plot_decomp_results([decomp_result], editor_ranges)

    return ret_ranges