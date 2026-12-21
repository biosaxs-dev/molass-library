"""
    DataObjects.SecSacsData.py
"""
import os
import numpy as np
from glob import glob
from time import time
from importlib import reload
import logging
from molass_legacy._MOLASS.SerialSettings import set_setting
from molass.Global.DidYouMean import DidYouMeanMixin
# Below this mapped-coverage ratio, trimmed_copy() warns that XR/UV frame
# ranges diverged too much (see the warning in trimmed_copy() for details).
TRIMMED_COVERAGE_WARN_RATIO = 0.7

def _baseline_selftest(M, recognition_curve):
    """Baseline self-test: detect buffer-frame contamination.

    Compares per-q-row negative fraction in the peak region between a
    buffer-mean-flat baseline (uses Otsu-classified buffer frames) and an
    endpoint-linear baseline (uses only the first and last frame).

    If using buffer information produces *more* negatives than the simple
    endpoint reference, the buffer frames are likely contaminated.

    Returns the one-sided Wilcoxon signed-rank p-value, or None if the
    test cannot be computed (too few q-rows with nonzero difference).
    """
    from scipy.stats import wilcoxon
    from molass.Baseline.BuffitBaseline import _otsu_threshold

    rc_y = recognition_curve.y
    normalized = (rc_y - rc_y.min()) / (rc_y.max() - rc_y.min() + 1e-30)
    otsu_thr = _otsu_threshold(normalized)
    buffer_mask = normalized < otsu_thr
    peak_mask = ~buffer_mask

    if peak_mask.sum() < 2 or buffer_mask.sum() < 2:
        return None

    n_q, n_f = M.shape

    # Endpoint-linear baseline (2-point per q-row)
    bl_endpoint = np.empty_like(M)
    for i in range(n_q):
        bl_endpoint[i, :] = np.linspace(M[i, 0], M[i, -1], n_f)

    # Buffer-mean flat baseline
    buf_mean = M[:, buffer_mask].mean(axis=1)
    bl_bufmean = buf_mean[:, None] * np.ones((1, n_f))

    # Per-q-row negative-fraction difference
    peak_cols = np.where(peak_mask)[0]
    per_q_nf = np.empty(n_q)
    for i in range(n_q):
        row_peak_ep = M[i, peak_cols] - bl_endpoint[i, peak_cols]
        row_peak_bm = M[i, peak_cols] - bl_bufmean[i, peak_cols]
        nf_ref = np.mean(row_peak_ep < 0)
        nf_test = np.mean(row_peak_bm < 0)
        per_q_nf[i] = nf_test - nf_ref

    nonzero = per_q_nf[per_q_nf != 0]
    if len(nonzero) < 10:
        return None

    _, p_value = wilcoxon(nonzero, alternative='greater')
    return float(p_value)

class SecSaxsData(DidYouMeanMixin):
    """
    A class to represent a SEC-SAXS data object.
    It contains a pair of :class:`~molass.DataObjects.XrData` and :class:`~molass.DataObjects.UvData` objects.
    It also contains the beamline information and mapping information if available.

    Attributes
    ----------
    xr : XrData or None
        The XR data object.
    uv : UvData or None
        The UV data object.
    trimmed : bool
        Indicates whether the data has been trimmed.
        This attribute is used to avoid minor redundant trimming operations which may cause inconsistency from the algorithmic reasons.
    mapping : MappingInfo or None
        The mapping information between XR and UV data.
    beamline_info : BeamlineInfo or None
        The beamline information.
    time_initialized : float
        The time when the object was initialized.
    time_required : float
        The time required for processing the data.
    time_required_total : float
        The total time required for processing all data. This includes the time required for processing the data
    datafiles : list of str or None
        The list of data files used for the analysis.
    logger : logging.Logger
        The logger object for logging messages.

    """

    def __init__(self, folder=None, object_list=None, uv_only=False, xr_only=False,
                 trimmed=False,
                 trimming=None,
                 remove_bubbles=False,
                 beamline_info=None,
                 mapping=None,
                 time_initialized=None,
                 datafiles=None,
                 uv_pickat=None,
                 uv_monitor=None,
                 xr_pickat=None,
                 debug=False):
        """ssd = SecSacsData(data_folder)
        
        Creates a SEC-SAXS data object.

        Parameters
        ----------
        folder : str, optional
            Specifies the folder path where the data are stored.
            It is required if the data_list parameter is ommitted.
        object_list : list, optional
            A list which includes [xr_data, uv_data]
            in this order to be used as corresponding data items.
            It is required if the folder parameter is ommitted.       
        uv_only : bool, optional
            If it is True, only UV data will be loaded
            to suppress unnecessary data access.
        xr_only : bool, optional
            If it is True, only XR data will be loaded
            to suppress unnecessary data access.
        trimmed : bool, optional
            If it is True, the data will be treated as trimmed.
        remove_bubbles : bool, optional
            If it is True, bubbles will be removed from the data.
        beamline_info : BeamlineInfo, optional
            If specified, the beamline information will be used.
        mapping : MappingInfo, optional
            If specified, the mapping information will be used.
        time_initialized : float, optional
            If specified, the time when the object was initialized.
            If it is None, the time will be set to the time taken for initialization.
        datafiles : list of str, optional
            If specified, the list of data files used for the analysis.
            If it is None, the data files will be set to the list of files loaded from the folder.
        uv_pickat : float, optional
            The wavelength (nm) at which to extract the UV elution profile.
            Defaults to 280 nm when None. Use 290 for samples like ATP or MY
            where the UV signal is measured at 290 nm.
        uv_monitor : float, optional
            Alias for ``uv_pickat``. Follows chromatography convention
            ("monitoring wavelength"). If both are given, ``uv_monitor`` wins.
        xr_pickat : float, optional
            The q-value (Å⁻¹) at which to extract the XR elution profile.
            Defaults to 0.02 when None.
        debug : bool, optional
            If True, enables debug mode for more verbose output.

        Examples
        --------
        >>> ssd = SecSacsData('the_data_folder')

        >>> uv_only_ssd = SecSacsData('the_data_folder', uv_only=True)
        """
        start_time = time()
        self.logger = logging.getLogger(__name__)
        from molass.Global.Quiet import suppress_if_quiet
        if folder is None:
            assert object_list is not None
            xr_data, uv_data = object_list
            self.datafiles = datafiles
        else:
            assert object_list is None
            with suppress_if_quiet(debug=debug):
                if uv_only:
                    xrM = None
                    xrE = None
                    qv = None
                else:
                    if not os.path.isdir(folder):
                        raise FileNotFoundError(f"Folder {folder} does not exist.")
                    
                    from molass.DataUtils.XrLoader import load_xr_with_options
                    xr_array, datafiles = load_xr_with_options(folder, remove_bubbles=remove_bubbles, logger=self.logger)
                    xrM = xr_array[:,:,1].T
                    xrE = xr_array[:,:,2].T
                    qv = xr_array[0,:,0]
                    set_setting('in_folder', folder)    # for backward compatibility
                    self.datafiles = datafiles

                if xr_only:
                    uvM, wv = None, None
                else:
                    from molass.DataUtils.UvLoader import load_uv
                    from molass.DataUtils.Beamline import get_beamlineinfo_from_settings
                    uvM, wv, conc_file = load_uv(folder, return_also_conc_file=True)
                    beamline_info = get_beamlineinfo_from_settings()
                    set_setting('uv_folder', folder)    # for backward compatibility
                    set_setting('uv_file', conc_file)   # for backward compatibility
                uvE = None
 
            if xrM is None:
                xr_data = None
            else:
                from molass.DataObjects.XrData import XrData
                xr_data = XrData(xrM, qv, None, xrE)
            self.xr_data = xr_data

            if uvM is None:
                uv_data = None
            else:
                from molass.DataObjects.UvData import UvData
                uv_data = UvData(uvM, wv, None, uvE)
    
        self.xr = xr_data
        self.uv = uv_data
        effective_uv_pickat = uv_monitor if uv_monitor is not None else uv_pickat
        if effective_uv_pickat is not None and self.uv is not None:
            self.uv.pickat = effective_uv_pickat
        if xr_pickat is not None and self.xr is not None:
            self.xr.pickat = xr_pickat
        self.trimmed = trimmed
        self.trimming = trimming
        self.mapping = mapping
        self.beamline_info = beamline_info
        if time_initialized is None:
            self.time_initialized = time() - start_time
        else:
            self.time_initialized = time_initialized
        self.time_required = self.time_initialized          # updated later in trimmed_copy() or corrected_copy()
        self.time_required_total = self.time_initialized    # updated later in trimmed_copy() or corrected_copy()

    def __repr__(self):
        parts = []
        if self.xr is not None:
            parts.append(f"xr={self.xr.M.shape[1]} frames")
        if self.uv is not None:
            parts.append(f"uv={self.uv.M.shape[1]} frames, pickat={self.uv.pickat}")
        parts.append(f"trimmed={self.trimmed}")
        return f"SecSaxsData({', '.join(parts)})"

    @property
    def is_corrected(self):
        """Whether the baseline was subtracted: ``True`` for the result of :meth:`corrected_copy` (molass-library#406).

        ``quick_decomposition`` of trimmed data that are not corrected gives another decomposition than the pipeline of the recipes
        (trim, **correct**, decompose); ``AnalysisInfo.trimmed`` is such data (the right object for ``trimmed_ssd=``)."""
        return bool(getattr(self, 'corrected', False))

    def has_xr(self):
        """ssd.has_xr()

        Returns whether the XR data is available.

        Parameters
        ----------
        None

        Returns
        -------
        has_xr : bool
            True if the XR data is available, False otherwise.
        """
        return self.xr is not None

    def has_uv(self):
        """ssd.has_uv()

        Returns whether the UV data is available.

        Parameters
        ----------
        None

        Returns
        -------
        has_uv : bool
            True if the UV data is available, False otherwise.
        """
        return self.uv is not None

    def plot_3d(self, **kwargs):
        """ssd.plot_3d(title=None, view_init=None, view_arrows=False, with_2d_section_lines=False, **kwargs)

            Plots a pair of 3D figures of UV and XR data.

            Parameters
            ----------
            title : str, optional
                If specified, add a super title to the plot.
                
            view_init   : dict, optional
                A dictionary which specifies the view_init parameters.
                The default is dict(elev=30, azim=-60) as of matplotlib 3.10.

            view_arrows : bool, optional
                If it is True, the 2D view arrows are drawn on the 3D plot.
                One of the arrows shows the elutional view, while the other
                shows the spectral view. The default is False.

            with_2d_section_lines : bool, optional
                If it is True, the 2D section lines are drawn on the 3D plot.
                The default is False.

            Returns
            -------
            result : PlotResult
                A PlotResult object which contains the following attributes.

                fig: Figure
                axes: Axes
        """
        debug = kwargs.pop('debug', False)
        if debug:
            import molass.PlotUtils.SecSaxsDataPlot
            reload(molass.PlotUtils.SecSaxsDataPlot)
        from molass.PlotUtils.SecSaxsDataPlot import plot_3d_impl
        return plot_3d_impl(self, **kwargs)
 
    def plot_compact(self, **kwargs):
        """ssd.plot_compact(title=None, baseline=False, ratio_curve=None, moment_lines=False, align_zero=False, **kwargs)

            Plots a pair of compact figures of UV and XR data.

            Parameters
            ----------
            title : str, optional
                If specified, add a super title to the plot.
            baseline : bool, optional
                If it is True, the baseline will be plotted.
            ratio_curve : Curve, optional    
                If specified, the ratio curve will be plotted.
            moment_lines : bool, optional
                If it is True, the moment lines will be plotted.
            align_zero : bool, optional
                If True, align the zero positions of the UV (twinx) and XR axes.
                Default is False so each trace is autoscaled independently and
                fills its own panel — preventing the smaller-amplitude trace
                from appearing near-flat (issue #120).

            Returns
            -------
            result : PlotResult
                A PlotResult object which contains the following attributes.

                fig: Figure
                axes: tuple of three Axes: ``(xr, uv_spectrum, xr_spectrum)``. ``axes[0]`` is the elution
                    panel (XR curve), ``axes[1]`` the UV absorbance vs wavelength, ``axes[2]`` the XR
                    scattering vs Q. The UV elution curve is drawn on a twin of ``axes[0]`` laid over
                    it: it is not in ``axes`` but is ``uv_ax`` below (also ``fig.axes[1]``), and mouse
                    events over the elution panel are reported for that twin, not for ``axes[0]``.
                    For XR-only data (no UV) the UV panels are left out: ``axes[1]`` is None, ``uv_ax``,
                    ``mapping``, ``uv_curve`` and ``mp_curve`` are None, and ``xr_curve`` is the XR elution.
                uv_ax: Axes, the twin y-axis of ``axes[0]`` that carries the mapped UV elution curve
                mapping: MappingInfo (if available)
                xr_curve: Curve (if available)
                uv_curve: Curve (if available)
                mp_curve: Curve (if available)
                moment: Moment of the XR data (if available)
        """
        debug = kwargs.get('debug', False)
        if debug:
            import molass.PlotUtils.SecSaxsDataPlot
            reload(molass.PlotUtils.SecSaxsDataPlot)
        from molass.PlotUtils.SecSaxsDataPlot import plot_compact_impl
        return plot_compact_impl(self, **kwargs)

    def make_trimming(self, **kwargs):
        """ssd.make_trimming(xr_qr=None, xr_mt=None, uv_wr=None, uv_mt=None)
        
        Returns a pair of indeces which should be used
        as slices for the spectral axis and the temporal axis
        to trim the data.

        Parameters
        ----------
        xr_qr : tuple of (int, int), optional
            The angular range (start, stop) to be used for the XR data.
            If it is None, the full range will be used.
        xr_mt : tuple of (int, int), optional
            The temporal range (start, stop) to be used for the XR data.
            If it is None, the full range will be used.
        uv_wr : tuple of (int, int), optional
            The wavelength range to be used for the UV data.
            If it is None, the full range will be used.
        uv_mt : tuple of (int, int), optional
            The temporal range (start, stop) to be used for the UV data.
            If it is None, the full range will be used.

        Returns
        -------
        trimming : TrimmingInfo
            A TrimmingInfo object which contains the trimming information.

        See Also
        --------
        ssd.copy()
        ssd.trimmed_copy() : Applies this trimming (or computes it internally
            when not given explicitly) to produce the trimmed SSD.

        Notes
        -----
        Pass ``debug=True`` to plot the raw peaks found in each channel, the
        peak-matching decision used to build the XR/UV mapping, and the
        final chosen slices -- useful for diagnosing why ``trimmed_copy()``
        chose a narrower-than-expected range for one channel (see also the
        ``UserWarning`` that :meth:`trimmed_copy` emits in that situation).

        Examples
        --------
        >>> trim = ssd.make_trimming()
        >>> trim_dbg = ssd.make_trimming(debug=True)  # plots peaks/mapping/slices
        """
        debug = kwargs.get('debug', False)
        if debug:
            import molass.Trimming.TrimmingUtils
            reload(molass.Trimming.TrimmingUtils)
        from molass.Trimming.TrimmingUtils import make_trimming_impl
        flowchange = False if self.trimmed else None
        return make_trimming_impl(self, flowchange=flowchange, **kwargs)

    def plot_trimming(self, trim=None, baseline=False, title=None, **kwargs):
        """ssd.plot_trimming(trim=None, baseline=False, title=None, return_fig=False, **kwargs)

        Plots a set of trimming info.

        Parameters
        ----------
        trim : TrimmingInfo or dict, optional
            The trimming information to be used for the plot.

        baseline : bool, optional
            If it is True, the baseline will be plotted.

        title : str, optional
            If specified, add a super title to the plot.
        
        return_fig : bool, optional
            If it is True, returns the figure object.

        Returns
        -------
        result : PlotResult
            A PlotResult object which contains the following attributes.

            fig: Figure
            axes: Axes
            trimming : TrimmingInfo
        """
        debug = kwargs.get('debug', False)
        if debug:
            import molass.PlotUtils.TrimmingPlot
            reload(molass.PlotUtils.TrimmingPlot)
        from molass.PlotUtils.TrimmingPlot import plot_trimming_impl
        if trim is None:
            trim = self.make_trimming(**kwargs)
        return plot_trimming_impl(self, trim, baseline=baseline, title=title, **kwargs)

    def copy(self, xr_slices=None, uv_slices=None, trimmed=False, trimming=None, mapping=None, datafiles=None):
        """ssd.copy(xr_slices=None, uv_slices=None)
        
        Returns a deep copy of this object.

        Parameters
        ----------
        xr_slices : (xr_islice, xr_jslice), optional.
            If specified, the returned copy contains the deep copies
            of elements xrM[xr_islice:xr_jslice] and qv[xr_islice].
            Otherwise, the returned copy contains the deep copies
            of elements xrM and qv.

        uv_slices : (uv_islice, uv_jslice), optional.
            If specified, the returned copy contains the deep copies
            of elements uvM[uv_islice:uv_jslice] and wv[uv_islice].
            Otherwise, the returned copy contains the deep copies
            of elements uvM and wv.

        Returns
        -------
        SecSaxsData
            A deep copy of the SSD object with the specified slices applied.

        Examples
        --------
        >>> copied_ssd = ssd.copy()
        >>> trimming = ssd.make_trimming()
        >>> trimmed_ssd = ssd.copy(xr_slices=trimming.xr_slices, uv_slices=trimming.uv_slices)

        """
 
        if self.xr is None:
            xr_data = None
        else:
            xr_data = self.xr.copy(slices=xr_slices)
            
        if self.uv is None:
            uv_data = None
        else:
            uv_data = self.uv.copy(slices=uv_slices)
            
        return SecSaxsData(object_list=[xr_data, uv_data], trimmed=trimmed, trimming=trimming,
                           beamline_info=self.beamline_info, mapping=mapping, 
                           time_initialized=self.time_initialized, datafiles=datafiles)

    def trimmed_copy(self, trimming=None, jranges=None, mapping=None, nsigmas=None, uv_wavelength=None,
                     xr_qr=None, small_angle_limit=None):
        """ssd.trimmed_copy(trimming=None, jranges=None, mapping=None, nsigmas=None, uv_wavelength=None, xr_qr=None, small_angle_limit=None)

        Parameters
        ----------
        trimming : TrimmingInfo, optional
            If specified, the trimming information will be used for the copy.
        jranges : tuple of (double, double), optional
            The temporal ranges to apply for trimming in the form of [(start1, end1), (start2, end2)].
        mapping : MappingInfo, optional
            If specified, the mapping information will be used for the copy.
            It must be provided if `jranges` is specified.
        nsigmas : int or float, optional
            If specified, passed to make_trimming() to control the σ-window width.
        uv_wavelength : tuple of (float or None, float or None), optional
            UV wavelength range in nm to include, as ``(wl_min, wl_max)``.
            Use ``None`` for either end to keep the dataset default
            (``None`` on the min side uses the instrument's usable wavelength start,
            typically ~250 nm; ``None`` on the max side uses the full upper end).
            Example: ``uv_wavelength=(None, 550)`` trims UV to ≤ 550 nm.
        xr_qr : tuple of (int, int), optional
            The angular range to keep, as q-point indices ``(start, stop)`` into the raw data.
            It is JSON-serializable, so it can be stored in ``trim_params`` of a recipe.
            Use it to keep the lowest-q points, which carry the interparticle effect
            (``xr_qr=(0, stop)``), or to pin the range on every machine.
        small_angle_limit : {'extended', 'guinier', 'none'}, optional
            How the start of the angular range is determined when ``xr_qr`` is not given:
            ``'extended'`` (legacy GUI default: extended Guinier limit and B(q) limit, keeps
            more low-q points), ``'guinier'`` (minimum of the Guinier range; the default
            before molass-library#342) or ``'none'`` (the whole measured range). If omitted,
            the global option ``small_angle_limit`` is used
            (``molass.Global.Options.set_molass_options``).

        Returns
        -------
        SecSaxsData
            A trimmed copy of the SSD object with the specified trimming specification applied.

        Warns
        -----
        UserWarning
            If XR and UV end up covering very different frame ranges after
            trimming/mapping (mapped coverage ratio below
            :data:`TRIMMED_COVERAGE_WARN_RATIO`). See :meth:`make_trimming`
            with ``debug=True`` to inspect why a given range was chosen
            (raw peaks, the peak-matching decision, and the final slices).

        Notes
        -----
        **Reproducibility across machines.** For data with a single elution peak
        per channel, the XR/UV mapping is estimated from a fit whose result can
        depend on the CPU/BLAS build (see molass-library#293). A one-frame
        difference in the automatic slices is then possible between machines.
        The quick decomposition is designed to be insensitive to this
        (``rg_order_weight``), but if you need identical trimmed data on
        several machines, record the slices once and pass them explicitly:

        >>> auto = ssd.make_trimming()
        >>> print(auto.xr_slices, auto.uv_slices)       # note the temporal slices
        >>> trim = auto.copy(xr_slices=(auto.xr_slices[0], slice(95, 1327)),
        ...                  uv_slices=(auto.uv_slices[0], slice(0, 1486)))
        >>> trimmed = ssd.trimmed_copy(trimming=trim)   # same frames on every machine
        """
        start_time = time()
        from molass.Global.Quiet import suppress_if_quiet
        with suppress_if_quiet():
            if trimming is None:
                uv_wr = None
                if uv_wavelength is not None and self.uv is not None:
                    from bisect import bisect_right
                    wl_min_nm, wl_max_nm = uv_wavelength
                    default_start, default_stop = self.uv.get_usable_wrange()
                    wl = self.uv.wv
                    start = bisect_right(wl, wl_min_nm) if wl_min_nm is not None else default_start
                    stop  = bisect_right(wl, wl_max_nm) if wl_max_nm is not None else default_stop
                    uv_wr = (start, stop)
                if nsigmas is not None:
                    trimming = self.make_trimming(nsigmas=nsigmas, uv_wr=uv_wr, xr_qr=xr_qr,
                                                  small_angle_limit=small_angle_limit, debug=False)
                else:
                    trimming = self.make_trimming(jranges=jranges, mapping=mapping, uv_wr=uv_wr, xr_qr=xr_qr,
                                                  small_angle_limit=small_angle_limit, debug=False)
            else:
                assert jranges is None, "jranges must be None if trimming is specified."
                assert nsigmas is None, "nsigmas must be None if trimming is specified."
                assert xr_qr is None and small_angle_limit is None, \
                    "xr_qr and small_angle_limit must be None if trimming is specified."
        result = self.copy(xr_slices=trimming.xr_slices, uv_slices=trimming.uv_slices,
                           trimmed=True, trimming=trimming,
                           mapping=mapping,
                           datafiles=self.datafiles)
        result.time_required = time() - start_time
        result.time_required_total = self.time_required_total + result.time_required

        # Sanity check (molass-library#270 follow-up): warn when XR and UV end up
        # covering very different frame ranges after trimming/mapping -- this can
        # silently inflate UV_LRF_residual/UV_2D_fitting during optimize_rigorously()
        # by extrapolating UV data into frames it doesn't really cover.
        if result.xr is not None and result.uv is not None and trimming.mapping is not None:
            from molass.Mapping.SimpleMapper import compute_mapping_coverage
            mp = trimming.mapping
            try:
                coverage = compute_mapping_coverage(result.xr.jv, result.uv.jv, mp.slope, mp.intercept)
            except Exception:
                coverage = None
            if coverage is not None and coverage < TRIMMED_COVERAGE_WARN_RATIO:
                import warnings
                warnings.warn(
                    f"XR and UV cover very different frame ranges after trimming "
                    f"(mapped coverage ratio={coverage:.2f}; XR: {len(result.xr.jv)} frames, "
                    f"UV: {len(result.uv.jv)} frames). This can inflate UV_LRF_residual/"
                    f"UV_2D_fitting scores during optimize_rigorously() by extrapolating "
                    f"UV data into frames it doesn't really cover (see molass-library#270). "
                    f"Inspect with ssd.make_trimming(debug=True), or pass an explicit "
                    f"mapping= to trimmed_copy() if the auto-estimated one looks wrong.",
                    UserWarning, stacklevel=2,
                )

        return result

    def set_baseline_method(self, method):
        """ssd.set_baseline_method(method)

        Sets the baseline method to be used for the baseline correction.

        See also: `Baseline Correction <https://biosaxs-dev.github.io/molass-tutorial/chapters/04/data_correction.html>`_

        Parameters
        ----------
        method : str or (str, str)
            Specifies the baseline method to be used.
            If it is a string, it will be used for both XR and UV data.
            If it is a tuple of two strings, the first string will be used for XR data
            and the second string will be used for UV data.

            The available methods are:

            - ``linear`` : Linear baseline (default)
            - ``uvdiff`` : UV differential method (for UV data only)
            - ``integral`` : Integral method

        Returns
        -------
        None
        """
        if isinstance(method, str):
            method = (method, method)
        if self.xr is not None:
            self.xr.set_baseline_method(method=method[0])
        if self.uv is not None:
            self.uv.set_baseline_method(method=method[1])

    def get_baseline_method(self):
        """ssd.get_baseline_method()

        Returns the baseline method used for the baseline correction.

        See also: `Baseline Correction <https://biosaxs-dev.github.io/molass-tutorial/chapters/04/data_correction.html>`_

        Parameters
        ----------
        None

        Returns
        -------
        method : (str, str)
            A tuple of two strings which contains the baseline methods used for XR and UV data.
            If the baseline method is the same for both XR and UV data,
            it returns a single string instead of a tuple.
        """
        xr_method = self.xr.get_baseline_method() if self.xr is not None else None
        uv_method = self.uv.get_baseline_method() if self.uv is not None else None
        if xr_method == uv_method:
            ret_method = xr_method
        else:
            ret_method = (xr_method, uv_method)
        return ret_method

    def set_anomaly_mask(self, mask=None):
        """Declare that this dataset contains anomalous frames to exclude.

        Delegates to ``self.xr.set_anomaly_mask()`` (and ``self.uv``
        if present).  See :meth:`SsMatrixData.set_anomaly_mask` for
        full documentation.

        When *mask* is ``None`` (the default), this method first tries
        :meth:`~molass.DataObjects.SsMatrixData.SsMatrixData.detect_anomaly`
        on the **pre-correction** recognition curve.  If a region is found,
        it is used as an explicit mask (equivalent to passing it directly).
        If nothing is found, the mask is stored as ``None`` and detection is
        deferred to ``corrected_copy()``, which checks the post-correction
        recognition curve instead — with a UserWarning so the caller is aware.

        **Effect on downstream steps**:

        - ``corrected_copy()`` — excluded frames are **linearly interpolated**
          in the XR data matrix (and the corresponding UV frames via the
          XR↔UV mapping), then excluded from the LPM baseline anchor pool.
          The interpolated data is what the corrected SSD carries.
        - ``optimize_rigorously()`` — when ``trimmed_ssd`` is provided
          (Pattern B), the trimmed data is interpolated in the same way
          before the optimizer sees it.  The optimizer therefore never
          evaluates the objective on anomaly frames; the smooth bridge
          values are fitted instead.  The MplMonitor dashboard marks
          these regions with translucent bands so the interpolated section
          is visually distinguishable from real data.

        .. note::
            For mild anomalies, prefer ``allow_negative_peaks=True`` in
            ``quick_decomposition()`` instead.  This method excludes frames
            from the data matrix and can be too aggressive for some datasets.
            Use ``ssd.xr.get_icurve()`` after calling this to verify the
            signal is not destroyed.

        Parameters
        ----------
        mask : array-like of bool, slice, or None, optional
            Frames to exclude.  When a ``slice`` is given, start/stop are
            interpreted as frame numbers.  When ``None``, auto-detection
            via :meth:`~molass.DataObjects.SsMatrixData.SsMatrixData.detect_anomaly`
            is attempted first.

        Returns
        -------
        slice or None
            The detected anomaly slice when auto-detection was used, or
            *mask* when an explicit mask was supplied, or ``None``.

        See Also
        --------
        SsMatrixData.detect_anomaly : Pre-correction anomaly detection algorithm.
        """
        import numpy as np
        import warnings

        # Auto-detect from pre-correction recognition curve
        if mask is None:
            detected = self.xr.detect_anomaly()
            if detected is not None:
                mask = detected
                warnings.warn(
                    f"set_anomaly_mask(): anomaly auto-detected at frames "
                    f"{detected.start}–{detected.stop - 1} "
                    f"({detected.stop - detected.start} frames). "
                    f"Pass mask=slice({detected.start}, {detected.stop}) to suppress this message.",
                    UserWarning, stacklevel=2,
                )
            else:
                warnings.warn(
                    "set_anomaly_mask(): no anomaly found in the pre-correction recognition curve. "
                    "Detection is deferred to corrected_copy() (post-correction). "
                    "If you know the frame range, pass it explicitly: "
                    "ssd.set_anomaly_mask(mask=slice(start, stop)).",
                    UserWarning, stacklevel=2,
                )

        # Capture pre-mask signal range for safety check
        pre_range = np.ptp(self.xr.get_icurve().y)

        self.xr.set_anomaly_mask(mask=mask)
        if self.uv is not None:
            self.uv.set_anomaly_mask(mask=mask)

        # Safety check: warn if signal was drastically reduced (issue #75)
        post_range = np.ptp(self.xr.get_icurve().y)
        if pre_range > 0 and post_range / pre_range < 0.1:
            warnings.warn(
                f"XR signal range dropped by {(1 - post_range/pre_range)*100:.0f}% after anomaly masking "
                f"({pre_range:.2e} -> {post_range:.2e}). The mask may be too aggressive. "
                f"Consider using allow_negative_peaks=True in quick_decomposition() instead.",
                stacklevel=2,
            )

        return mask

    def set_allow_negative_peaks(self, value=True, mask=None):
        """Deprecated: use ``set_anomaly_mask(mask)`` instead."""
        import warnings
        warnings.warn(
            "set_allow_negative_peaks() is deprecated; use set_anomaly_mask(mask) instead.",
            DeprecationWarning, stacklevel=2,
        )
        if value:
            self.set_anomaly_mask(mask=mask)
        else:
            self.xr.has_anomaly_mask = False
            self.xr.anomaly_mask = None
            if self.uv is not None:
                self.uv.has_anomaly_mask = False
                self.uv.anomaly_mask = None

    def corrected_copy(self, baseline=None, debug=False, **baseline_kwargs):
        """ssd.corrected_copy()
        
        Returns a deep copy of this object which has been corrected
        subtracting the baseline from the original data.
        
        Parameters
        ----------
        baseline : ndarray or None, optional
            Pre-computed 2D baseline array for XR data (same shape as
            ``ssd.xr.M``).  When provided, this baseline is used directly
            instead of computing one via :meth:`get_baseline2d`.
            **Note**: applies to XR only — the UV baseline is always
            computed internally.
        debug : bool, optional
            If True, enables debug mode for more verbose output.
        **baseline_kwargs :
            Additional keyword arguments forwarded to :meth:`get_baseline2d`
            for both XR and UV.

        Returns
        -------
        SecSaxsData
            A deep copy of the SSD object with the baseline correction applied.

        Examples
        --------
        >>> corrected = ssd.corrected_copy()                          # standard LPM
        >>> ssd.set_anomaly_mask()                                    # for negative-peak datasets
        >>> corrected = ssd.corrected_copy()                          # LPM with negative frames masked
        >>> corrected = ssd.corrected_copy(baseline=my_baseline)      # pre-computed XR baseline
        """
        start_time = time()
        from molass.Global.Quiet import suppress_if_quiet
        ssd_copy = self.copy(trimmed=self.trimmed, trimming=self.trimming, datafiles=self.datafiles)

        with suppress_if_quiet(debug=debug):
            if baseline is not None:
                import warnings
                warnings.warn(
                    "Pre-computed baseline applies to XR only; "
                    "UV baseline is computed normally.",
                    stacklevel=2,
                )
                ssd_copy.xr.M -= baseline
            else:
                baseline = ssd_copy.xr.get_baseline2d(debug=debug, **baseline_kwargs)
                ssd_copy.xr.M -= baseline

            # Unified anomaly detection across XR and UV channels.
            # When set_anomaly_mask() was called, both xr and uv have the flag.
            # Detect XR anomalies via recognition_curve < 0 on the CORRECTED data.
            # Note: pre-correction detection was attempted but rejected because
            # buffer noise in the pre-correction recognition curve produces too
            # many false positives (e.g. 152/1445 frames for MY), and interpolating
            # those frames destroys the peak region and UV-XR mapping.
            # UV auto-detection is NOT done because uv_icurve.y < 0 is normal
            # for absorbing samples (e.g. 290nm) and would destroy actual signal.
            # UV is interpolated only for frames mapped from XR-detected anomalies.
            xr_exclude = self._resolve_neg_peak_exclude(ssd_copy.xr)

            if ssd_copy.uv is not None:
                baseline = ssd_copy.uv.get_baseline2d(debug=debug, **baseline_kwargs)
                ssd_copy.uv.M -= baseline

        # Interpolate XR for XR-detected anomalies
        if xr_exclude is not None and xr_exclude.any():
            self._interpolate_excluded(ssd_copy.xr.M, xr_exclude)
            # Map to UV and interpolate corresponding frames
            if ssd_copy.uv is not None:
                mapping = self.get_mapping()
                if mapping is not None and not isinstance(mapping, tuple):
                    xr_jv = ssd_copy.xr.jv
                    uv_jv = ssd_copy.uv.jv
                    xr_frames_excluded = xr_jv[xr_exclude]
                    uv_frames_mapped = mapping.slope * xr_frames_excluded + mapping.intercept
                    uv_lo, uv_hi = uv_frames_mapped.min(), uv_frames_mapped.max()
                    uv_exclude = (uv_jv >= uv_lo) & (uv_jv <= uv_hi)
                    if uv_exclude.any():
                        self._interpolate_excluded(ssd_copy.uv.M, uv_exclude)

        # Cache the mask for visualization (plot bands)
        if xr_exclude is not None:
            ssd_copy.xr.anomaly_mask = xr_exclude

        ssd_copy.time_required = time() - start_time
        ssd_copy.time_required_total = self.time_required_total + ssd_copy.time_required
        ssd_copy.corrected = True  # flag for optimize_rigorously() Pattern A/B warning (#164)
        return ssd_copy

    @staticmethod
    def _resolve_neg_peak_exclude(xr):
        """Resolve anomaly mask into a bool exclude mask (or None).

        When auto-detecting (``anomaly_mask=None``), frames where the
        recognition curve is negative are flagged.
        """
        if not getattr(xr, 'has_anomaly_mask', False):
            return None
        np_mask = getattr(xr, 'anomaly_mask', None)
        jv = xr.jv
        if np_mask is None:
            return xr.get_recognition_curve().y < 0
        elif isinstance(np_mask, slice):
            i_start = np.searchsorted(jv, np_mask.start) if np_mask.start is not None else None
            i_stop  = np.searchsorted(jv, np_mask.stop, side='right') if np_mask.stop is not None else None
            exclude = np.zeros(len(jv), dtype=bool)
            exclude[slice(i_start, i_stop)] = True
            return exclude
        else:
            return np.asarray(np_mask, dtype=bool)

    @staticmethod
    def _interpolate_excluded(M, exclude):
        """Replace excluded columns with per-row linear interpolation.

        For each row of *M*, the excluded columns are replaced with values
        linearly interpolated between the last included column before the
        excluded region and the first included column after it.  If the
        excluded region touches an edge, the nearest included value is used
        (constant extrapolation).
        """
        idx = np.where(exclude)[0]
        if len(idx) == 0:
            return
        i_lo, i_hi = idx[0], idx[-1]
        n_cols = M.shape[1]
        # Boundary values for interpolation
        val_left = M[:, i_lo - 1] if i_lo > 0 else M[:, i_hi + 1] if i_hi + 1 < n_cols else np.zeros(M.shape[0])
        val_right = M[:, i_hi + 1] if i_hi + 1 < n_cols else val_left
        if i_lo == 0:
            val_left = val_right
        n_exc = i_hi - i_lo + 1
        for k, j in enumerate(range(i_lo, i_hi + 1)):
            t = (k + 1) / (n_exc + 1)
            M[:, j] = val_left * (1 - t) + val_right * t

    def estimate_mapping(self, debug=False):
        """ssd.estimate_mapping()
        Estimates the mapping information between UV and XR data.

        With two or more matched peaks the mapping is fitted through sub-frame peak
        positions (centroids of the peak cores, see
        :func:`molass.Mapping.SimpleMapper.refine_peak_position`), which on clean
        simulated data with noise resolves the mapping to a few hundredths of an XR frame
        (integer apex positions limited it to about one frame). With a single peak the
        mapping rests on the peak moment and the curve extent, and is much less certain.
        The resolution still degrades with noise, peak asymmetry and unresolved overlaps;
        ``MappingInfo.xr_peaks`` / ``uv_peaks`` remain the integer apex *indices* (not frame
        numbers; see ``xr_peak_frames`` / ``uv_peak_frames``). ``MappingInfo.resolution_frames``
        estimates the noise-limited uncertainty of the mapping in XR frames (``None`` for a
        single-peak mapping); asymmetry and overlap come on top of it.

        ``MappingInfo.quality`` (shape correlation of the XR curve and the mapped UV curve, and the
        coverage of the UV range) is checked here: a mapping below the thresholds raises a
        ``UserWarning`` that points to ``plot_diagnostics()``.

        Parameters
        ----------
        debug : bool, optional
            If True, enables debug mode for more verbose output.
        Returns
        -------
        mapping : MappingInfo
            A MappingInfo object which contains the mapping information.
            If the mapping information is not available, returns None.
        """
        if debug:
            import molass.Mapping.SimpleMapper
            reload(molass.Mapping.SimpleMapper)
        from molass.Mapping.SimpleMapper import estimate_mapping_impl
        from molass.Mapping.MappingInfo import MIN_SHAPE_CORRELATION, MIN_COVERAGE

        if self.uv is None:
            from molass.Except.ExceptionTypes import InconsistentUseError
            raise InconsistentUseError("estimate_mapping is not for XR-only data.")

        xr_curve = self.xr.get_icurve()
        uv_curve = self.uv.get_icurve()
        from molass.Global.Options import get_molass_options
        if get_molass_options('anomaly_handling'):
            # kept out of the default course: the plain estimation unless the UV curve has an irregular end
            from molass.Trimming.AnomalyHandler import estimate_mapping_handling_anomaly
            self.mapping = estimate_mapping_handling_anomaly(xr_curve, uv_curve, debug=debug)
        else:
            self.mapping = estimate_mapping_impl(xr_curve, uv_curve, debug=debug)
        if not self.mapping.is_plausible():
            q = self.mapping.quality
            import warnings
            warnings.warn(
                f"The estimated XR/UV mapping (slope={self.mapping.slope:.3g}, intercept={self.mapping.intercept:.3g}) "
                f"looks implausible: the mapped UV curve correlates with the XR curve at {q.correlation:.2f} "
                f"(warning below {MIN_SHAPE_CORRELATION}) and {q.coverage:.0%} of the UV range lies inside the XR range "
                f"(warning below {MIN_COVERAGE:.0%}). Inspect it with ssd.get_mapping().plot_diagnostics().",
                UserWarning, stacklevel=2)
        return self.mapping

    def get_mapping(self):
        """ssd.get_mapping()

        Returns the mapping information object.

        Parameters
        ----------
        None

        Returns
        -------
        mapping : MappingInfo
            A MappingInfo object which contains the mapping information.
            If the mapping information is not available, returns None.
        """
        if self.mapping is None:
            if self.uv is None:
                self.mapping = (1, 0)  # identity mapping for XR-only data
            else:
                self.estimate_mapping()
        return self.mapping

    def get_concfactor(self):
        """ssd.get_concfactor()
        Returns the concentration factor from the beamline information.

        Parameters
        ----------
        None

        Returns
        -------
        concfactor : float or None
            The concentration factor from the beamline information.
            If the beamline information is not available, returns None.
        """
        if self.beamline_info is None:
            return None
        else:
            return self.beamline_info.get_concfactor()

    @classmethod
    def from_legacy_sd(cls, sd, include_uv=False):
        """Construct an SSD from a legacy SerialData (``sd``) object.

        This is the Phase 1 bridge for the SD → SSD migration.  Once an SSD
        is built from ``sd``, the full library pipeline is available:

            ssd_raw      = SecSaxsData.from_legacy_sd(sd)
            ssd_trimmed  = ssd_raw.trimmed_copy()   # applies library q-trimming
            ssd_corrected = ssd_trimmed.corrected_copy()
            rg = ssd_corrected.get_rg_curve()       # library-quality rg_curve

        Parameters
        ----------
        sd : SerialData
            Legacy data object.  ``sd.xray_array`` must be of shape
            ``(n_q, n_frames, 3)`` where the last axis holds ``[q, I, E]``.
        include_uv : bool
            Not yet implemented — reserved for Phase 3.  Ignored for now.

        Returns
        -------
        SecSaxsData  (untrimmed, uncorrected — same state as loading from folder)
        """
        xr_M  = sd.xray_array[:, :, 1]          # (n_q, n_frames)
        xr_E  = sd.xray_array[:, :, 2]          # (n_q, n_frames)
        xr_qv = np.asarray(sd.qvector)          # (n_q,)
        xr_jv = np.arange(xr_M.shape[1])        # 0-based, caller can override

        return cls.from_arrays(xr_M, xr_qv, xr_E, xr_jv=xr_jv, trimmed=False)

    @classmethod
    def from_arrays(cls, xr_M, xr_qv, xr_E, xr_jv=None,
                    uv_M=None, uv_wv=None, uv_E=None, uv_jv=None,
                    trimmed=False):
        """Construct an SSD directly from numpy arrays, without reading from disk.

        This is the array-level entry point for the SD → SSD migration path.
        The primary use case is reconstructing an SSD from the ip_*.npy files
        exported by BackRunner or prepare_rigorous_folders, so that the full
        library pipeline (baseline correction, rg_curve) can be applied to
        GUI data without re-reading the raw data files.

        Parameters
        ----------
        xr_M : ndarray of shape (n_q, n_frames)
            XR intensity matrix (corrected or uncorrected).
        xr_qv : ndarray of shape (n_q,)
            q-values in Å⁻¹.
        xr_E : ndarray of shape (n_q, n_frames)
            XR error matrix.
        xr_jv : ndarray of shape (n_frames,) or None
            Original frame numbers.  If None, defaults to ``np.arange(n_frames)``.
        uv_M : ndarray or None
            UV absorbance matrix.  If None, SSD is XR-only.
        uv_wv : ndarray or None
            UV wavelengths (nm).
        uv_E : ndarray or None
            UV error matrix (rarely used).
        uv_jv : ndarray or None
            UV frame numbers.
        trimmed : bool
            Whether this data is already trimmed (sets ``ssd.trimmed``).

        Returns
        -------
        SecSaxsData

        Examples
        --------
        Reconstruct from GUI ip_*.npy files::

            import numpy as np
            D   = np.load('ip_xr_D.npy')
            qv  = np.load('ip_xr_qvector.npy')
            E   = np.load('ip_xr_E.npy')
            jv  = np.load('ip_xr_jv.npy')          # optional
            ssd = SecSaxsData.from_arrays(D, qv, E, xr_jv=jv, trimmed=True)
            rg  = ssd.compute_rgcurve()             # skip baseline: data already corrected
        """
        from molass.DataObjects.XrData import XrData

        if xr_jv is None:
            xr_jv = np.arange(xr_M.shape[1])
        xr_data = XrData(xr_M, xr_qv, xr_jv, xr_E)

        uv_data = None
        if uv_M is not None:
            from molass.DataObjects.UvData import UvData
            if uv_jv is None:
                uv_jv = np.arange(uv_M.shape[1])
            uv_data = UvData(uv_M, uv_wv, uv_jv, uv_E)

        return cls(object_list=[xr_data, uv_data], trimmed=trimmed)

    def get_volume_mass_curve(self, score_min=0.6, intensity_frac=0.2, q_max=None, qmax_rg=None):
        """Per-frame volume-of-correlation mass along the elution, next to :meth:`get_rg_curve` (molass-library#381).

        For every frame with a reliable Guinier fit (score at least ``score_min``) and an I(0) of at least
        ``intensity_frac`` of the maximum, the concentration-free mass of
        :func:`molass.SAXS.VolumeMass.volume_of_correlation` is computed from the frame's own profile.
        Uses the cached :meth:`get_rg_curve`, so call it on the trimmed and corrected data. The integral runs to
        ``q_max`` (default 0.3 1/A, as in ATSAS DATVC) or, if ``qmax_rg`` is given, to ``min(q_max, qmax_rg / Rg)``.

        The mass is a protein calibration (0.77-0.95 of the sequence mass on 11 SASBDB proteins) and, like the Porod volume,
        follows Rg along the elution for non-compact particles: it cannot tell a conformational continuum
        from species of different size.

        Returns
        -------
        molass.SAXS.VolumeMass.VolumeMassCurve
            With ``frames``, ``rg``, ``i0``, ``vc``, ``mass`` (kDa) and a ``plot()`` method.
        """
        from molass.SAXS.VolumeMass import volume_mass_curve, DEFAULT_Q_MAX
        rgcurve = self.get_rg_curve()
        if not rgcurve.has_i0:
            # a curve restored from the disk cache carries no I(0): fit the frames again
            rgcurve = self.xr.compute_rgcurve()
        return volume_mass_curve(self.xr, rgcurve, score_min=score_min, intensity_frac=intensity_frac,
                                 q_max=DEFAULT_Q_MAX if q_max is None else q_max, qmax_rg=qmax_rg)

    def get_rg_curve(self, progress_cb=None):
        """Compute the per-frame Rg curve from the corrected XR data, with caching.

        Runs a Guinier fit on every elution frame independently and returns
        the results as an ``RgCurve`` object.  The result is cached on this
        instance, so repeated calls are free.

        This is the recommended entry point for obtaining the Rg curve before
        decomposition.  Pass the returned object to ``quick_decomposition()``
        and ``optimize_rigorously()`` to avoid redundant recomputation::

            rgcurve = corrected.get_rg_curve()            # computed once, cached
            decomp   = corrected.quick_decomposition(rgcurve=rgcurve)
            run      = decomp.optimize_rigorously(rgcurve=rgcurve, ...)

        Parameters
        ----------
        progress_cb : callable or None, optional
            Optional callback ``(rg_buffer, j)`` called after each frame.
            ``rg_buffer`` is a float array of accumulated Rg values (0 for
            not-yet-computed frames); ``j`` is the 0-based column index.
            The signature is compatible with the legacy ``ProgressCallback``
            so GUI callers can drive a progress bar and live Rg overlay.
            Ignored if the result is already cached.

        Returns
        -------
        rgcurve : molass.Guinier.RgCurve.RgCurve
            An ``RgCurve`` with attributes:

            - ``.x`` — frame indices (integer array)
            - ``.y`` — Rg values in Å; ``NaN`` where Guinier fit failed
            - ``.scores`` — Guinier fit quality scores (0–1)

        Notes
        -----
        Opt-in disk cache (molass-library#376): after ``molass.set_cache_dir(path)`` (or with the
        environment variable ``MOLASS_CACHE_DIR``) the curve is also stored there, keyed by the XR data
        and the trimming, and loaded instead of refitting every frame in a later process. A curve
        loaded from disk carries Rg, scores and I(0), not the per-frame Guinier results.

        See also
        --------
        XrData.compute_rgcurve : underlying computation (no caching)
        Decomposition.get_rg_curve : same pattern on a Decomposition object
        """
        if getattr(self, '_rgcurve', None) is None:
            path, rgcurve = self._rg_curve_from_cache()
            if rgcurve is None:
                rgcurve = self.xr.compute_rgcurve(progress_cb=progress_cb)
                self._rg_curve_to_cache(path, rgcurve)
            self._rgcurve = rgcurve
        return self._rgcurve

    def _rg_curve_from_cache(self):
        """``(cache path or None, cached RgCurve or None)`` of the opt-in disk cache."""
        from molass.Global.Cache import get_cache_dir
        cache_dir = get_cache_dir()
        path = rgcurve = None
        if cache_dir is not None:
            from molass.Guinier.RgCurveCache import ssd_cache_path, load_rg_curve_cache
            try:
                path = ssd_cache_path(cache_dir, self)
                rgcurve = load_rg_curve_cache(path, self)
            except TypeError:
                path = None                    # object-valued data cannot be fingerprinted: no caching
        return path, rgcurve

    def _rg_curve_to_cache(self, path, rgcurve):
        if path is not None:
            from molass.Guinier.RgCurveCache import save_rg_curve_cache
            try:
                save_rg_curve_cache(path, self, rgcurve)
            except OSError:
                pass                           # an unwritable cache is not an error

    def start_rg_curve_process(self, low_priority=True):
        """Compute the Rg curve in a separate process and return an :class:`~molass.Guinier.RgCurveProcess.RgCurveJob`.

        Same result as :meth:`get_rg_curve`, but the pure-Python Guinier loop does not run in this
        process, so a GUI is not slowed down by it (it would keep the GIL in a thread). The XR data
        are shared with the child, not copied. Poll the job from a timer::

            job = corrected.start_rg_curve_process()
            ...
            n_done, rg_so_far = job.progress()      # live values, 0 for frames not yet fitted
            outcome = job.poll()                    # None while running, else ('done', curve) ...

        or just ``rgcurve = job.result()`` to wait. When the job is done, the curve is stored on this
        object (and in the disk cache, if one is set), so later :meth:`get_rg_curve` calls are free.
        If the curve is already known, the job is finished immediately and starts no process.

        Parameters
        ----------
        low_priority : bool, optional
            Run the child at below-normal priority so that the GUI wins when both need the CPU.

        Notes
        -----
        The curve comes back in the slim form of the disk cache: Rg, scores and I(0), without the
        per-frame Guinier results. A script that starts a job must be importable without side
        effects (``if __name__ == "__main__":``), as for any ``spawn`` child.
        """
        from molass.Guinier.RgCurveProcess import RgCurveJob
        if getattr(self, '_rgcurve', None) is not None:
            return RgCurveJob.finished(self._rgcurve)
        path, rgcurve = self._rg_curve_from_cache()
        if rgcurve is not None:
            self._rgcurve = rgcurve
            return RgCurveJob.finished(rgcurve)

        def store(curve):
            self._rg_curve_to_cache(path, curve)
            if getattr(self, '_rgcurve', None) is None:
                self._rgcurve = curve

        return RgCurveJob(self.xr, on_done=store, low_priority=low_priority)

    def homogeneity(self, pairs=None, delta=0.0, q1=None, q2=None, cores=None, rgcurve=None, min_score=0.5,
                    mapping=None, title=None):
        """Homogeneity analysis of the elution peaks from ratios of concentration proxies.

        A ratio of two proxies of the concentration (``I(0)``, ``I(q)``, ``A<wavelength>``) is
        flat across the peak of a single species and changes where the composition changes.
        The ratios differ in what they are sensitive to: size and shape (XR only, e.g. ``I(0)/I(q1)``),
        spectrum (UV only, e.g. ``A260/A280``), mass per absorbance (``I(0)/A280``, the classical
        I(0)/c). Only XR/UV ratios depend on the UV->XR mapping.

        The result gives curves and descriptive statistics (SD, noise, tilt, curvature), not a
        pure/impure verdict. A mapping error shows as a *tilt* of the XR/UV ratios, a
        concentration-dependent effect as a *curvature*; see ``HomogeneityResult``.

        Parameters
        ----------
        pairs : list of (str, str) or None
            ``(numerator, denominator)`` proxy names, e.g. ``[("I(0)", "A280"), ("A260", "A280")]``.
            None selects the default set: the classical ``I(0)/I(q1)`` and ``I(0)/A280`` plus
            ``I(q1)/I(q2)``, ``A260/A280``, ``A280/A290``, ``A320/A280`` (XR-only pairs without UV).
        delta : float
            Shift of the UV->XR mapping in XR frames (+ = later); 0 is the estimated mapping.
        q1, q2 : float or None
            q values (1/A) of the default ``I(q1)``, ``I(q2)``; None means ``q1 = 0.7 / median Rg``
            and ``q2 = 3 * q1``.
        cores : list of (int, int) or None
            Frame ranges of the peak cores; None finds them from the A280 curve (or the XR curve)
            as the frames above 30 % of each peak height.
        rgcurve : RgCurve or None
            The per-frame Guinier results for ``I(0)``; None uses ``get_rg_curve()`` (cached).
        min_score : float
            Guinier fits scoring below this are ignored in ``I(0)``.
        mapping : MappingInfo, Mapping, (slope, intercept) or None
            The UV->XR mapping for the UV proxies; None uses ``get_mapping()`` (the estimated one).
            A rigorous result's optimized mapping is used by ``Decomposition.homogeneity()``.
        title : str or None
            Suptitle of ``result.plot()`` saying where the figure comes from (kept by ``shifted()``
            and ``reselect()``); None for none. ``Decomposition.homogeneity()`` sets
            ``dataset | model | method | mapping`` like ``plot_components(title='auto')``.

        Returns
        -------
        molass.Homogeneity.Report.HomogeneityResult

        Examples
        --------
        ::

            result = corrected.homogeneity()
            print(result.summary())
            result.plot()
            result.shifted(-0.75).plot()          # does a sub-frame mapping shift flatten the XR/UV ratios?
            result.reselect([("I(0)", "A280"), ("I(0)", "A260")])
        """
        from molass.Homogeneity.Report import compute_homogeneity
        return compute_homogeneity(self, pairs=pairs, delta=delta, q1=q1, q2=q2, cores=cores,
                                   rgcurve=rgcurve, min_score=min_score, mapping=mapping, title=title)

    def recommend_decomposition_options(self, egh_overlap_threshold=1.3, confirm_with_uv=False, uv_tolerance=10):
        """Recommend keyword arguments for ``quick_decomposition()`` by detecting peaks.

        Use when: you need the number of components, the peak positions and a ranks hint (rank 2 for an interparticle effect) before ``quick_decomposition``.

        Uses EGH peeling to identify elution components robustly.  Consecutive
        EGH peaks whose spacing/sigma_sum ratio falls below *egh_overlap_threshold*
        are merged into a single component.

        Example::

            opts = corrected.recommend_decomposition_options()
            # → {'num_components': 2, 'xr_peakpositions': [145, 220]}
            # or → {'num_components': 3, 'proportions': [1, 1, 1]}
            opts['num_components'] = 3    # easy override
            decomp = corrected.quick_decomposition(**opts)

        Parameters
        ----------
        egh_overlap_threshold : float, optional
            EGH peak pairs with spacing/sigma_sum below this value are merged
            into one component.  Default 1.3.
        confirm_with_uv : bool, optional
            If True, leave out the detected peaks that the XR/UV mapping does not
            also see (see :meth:`get_confirmed_peaks`), but only when the mapping rests
            on at least 3 matched peaks and at least two peaks are confirmed. Well
            separated proteins such as ``molass_benchmarks.PROTEINS5`` then give their
            five peaks instead of seven (two spurious ones). With fewer mapping peaks an
            unconfirmed peak is often a real component overlapping a confirmed one
            (SAMPLE1), so the detected peaks stay. Default False.
        uv_tolerance : int, optional
            Tolerance in frames of ``confirm_with_uv``. Default 10.

        Returns
        -------
        RecommendedOptions
            A dict of keyword arguments for ``quick_decomposition()`` (the keys are as before) with the
            sentences that say why in its ``reasons`` attribute; ``opts.explain()`` prints them. What the
            keys mean: ``num_components`` is the count the EGH peeling gives after merging overlapping
            peaks; ``xr_peakpositions`` (well-separated peaks) pins the components to those frames;
            ``proportions`` (overlapping peaks, or no peak found) is an equal-area split, which for
            ``num_components = 1`` is trivial (one component fitted to the whole curve) and for more
            components a less certain start; ``ranks`` is ``[2, ...]`` when the lowest-q intensity is
            suppressed (a repulsive interparticle effect is suspected). The sentences are not updated
            when the options are edited afterwards. ``opts.info`` has the evidence behind the ranks hint:
            ``opts.info['low_q_ratio']`` and ``opts.info['low_q_threshold']`` (#488).

        See also
        --------
        recommend_decomposition : convenience wrapper that calls this method
            and then ``quick_decomposition(**opts)``.
        get_confirmed_peaks : the detected peaks with their confirmation by the mapping.
        low_q_suppression_ratio : the low-q ratio alone.
        Decomposition.recommend_ranks : the rank of each component of a decomposition (it can disagree with the hint, #487).
        """
        from molass.Decompose.Recommend import recommend_decomposition_options as _impl
        opts = _impl(self.xr, egh_overlap_threshold=egh_overlap_threshold)
        if confirm_with_uv and 'xr_peakpositions' in opts:
            from molass.Decompose.Recommend import confirm_peaks, restrict_to_confirmed
            confirmation = confirm_peaks(opts['xr_peakpositions'], self._get_mapping_peak_frames(), uv_tolerance)
            opts = restrict_to_confirmed(opts, confirmation)
        return opts

    def low_q_suppression_ratio(self):
        """The low-q ratio behind the ``ranks`` hint of :meth:`recommend_decomposition_options` (#488).

        Use when: you need the evidence (the low-q suppression ratio) behind the rank-2 hint of the recommended options.

        The lowest-q intensity of the leading profile of the peak frames over its Guinier extrapolation (below 0.95 the hint ``ranks=[2, ...]`` is given);
        ``None`` when it cannot be measured. It depends on the trimming.

        See also
        --------
        recommend_decomposition_options : ``opts.info`` has the ratio and the threshold.
        """
        from molass.Decompose.Recommend import low_q_suppression_ratio as _impl
        return _impl(self.xr)

    def diagnostics(self, run=False):
        """The reports that apply to these data now (ranks hint, component count, peak truncation, error scale), with the call to make; ``run=True`` shows their headlines (molass-library#491).

        Use when: you do not know which check of the data (ranks hint, component count, peak cut by the boundary, stated error) to make, or you want all of them at once.

        Returns a :class:`~molass.Diagnostics.DiagnosticsMenu` (``print()`` shows it); the data are not changed. For a decomposition see :meth:`Decomposition.diagnostics`.

        See also
        --------
        recommend_decomposition_options, explain_component_count : reports of the menu.
        molass.Diagnostics.register : add a report to the menu.
        """
        from molass.Diagnostics import diagnostics
        return diagnostics(self, run=run)

    def explain_component_count(self, egh_overlap_threshold=1.3):
        """Why ``recommend_decomposition_options()`` gives this number of components (molass-library#456).

        Use when: you want to know why the recommended number of components is what it is (the EGH peaks and the merge rule).

        Returns a ``ComponentCountExplanation``: the peaks of the EGH peeling (H, mu, sigma, tau), the spacing / sigma_sum ratio of every neighbouring
        pair against the merge threshold, which pairs merged, and the tau / sigma of the tallest peak fitted with a free tau (the peeling bounds
        ``tau >= 0``: a fronting main peak leaves a leading-edge remainder that can count as another peak). ``print()`` shows it.

        Example::

            print(corrected.explain_component_count())
        """
        from molass.Decompose.Recommend import explain_component_count as _impl
        return _impl(self.xr, egh_overlap_threshold=egh_overlap_threshold)

    def _get_mapping_peak_frames(self):
        """XR frames of the peaks the XR/UV mapping rests on; empty without UV data or with an implausible mapping."""
        if self.uv is None:
            return np.array([])
        mapping = self.get_mapping()
        if not mapping.is_plausible():
            return np.array([])
        return np.asarray(mapping.xr_peak_frames)

    def get_confirmed_peaks(self, tol=10, egh_overlap_threshold=1.3):
        """ssd.get_confirmed_peaks(tol=10)

        The detected XR peaks, each with the information whether the XR/UV mapping also sees a peak
        within *tol* frames of it.

        The detected peaks are those of :meth:`recommend_decomposition_options` (for the corrected data
        of PROTEINS5: 500, 562, 648, 758, 827, 871, 1103); the mapping peaks are
        ``estimate_mapping().xr_peak_frames`` (561, 648, 760, 825, 878). A peak seen in both is a
        well supported component (the five proteins), the others (500, 1103) are weak candidates.
        Either set can be passed to ``quick_decomposition(xr_peakpositions=...)`` (with
        ``num_components`` equal to their number); the confirmed ones are the safer start for well
        separated peaks. For overlapping species an unconfirmed peak can still be a real component.

        Parameters
        ----------
        tol : int, optional
            Tolerance in frames. Default 10.
        egh_overlap_threshold : float, optional
            See :meth:`recommend_decomposition_options`.

        Returns
        -------
        PeakConfirmation
            Named tuple ``(positions, confirmed, num_mapping_peaks, tolerance)``;
            ``confirmed_positions`` gives the confirmed positions. Without UV data (or with an
            implausible mapping) no peak is confirmed and ``num_mapping_peaks`` is 0.
        """
        from molass.Decompose.Recommend import _count_components_by_egh_peeling, confirm_peaks
        _, positions, _ = _count_components_by_egh_peeling(self.xr, egh_overlap_threshold=egh_overlap_threshold)
        return confirm_peaks(positions, self._get_mapping_peak_frames(), tol)

    def recommend_decomposition(self, **kwargs):
        """Automatically detect peaks and return a decomposition.

        Combines :meth:`recommend_decomposition_options` with
        :meth:`quick_decomposition`.  Any keyword argument overrides the
        automatic recommendation::

            # One-liner — fully automatic:
            decomp = corrected.recommend_decomposition()

            # Override a single field while keeping the rest automatic:
            decomp = corrected.recommend_decomposition(num_components=3)

        Parameters
        ----------
        **kwargs
            Any keyword accepted by ``quick_decomposition()``.  These are
            merged *after* the automatic options, so they take priority.

        Returns
        -------
        Decomposition
        """
        opts = self.recommend_decomposition_options()
        opts.update(kwargs)
        decomp = self.quick_decomposition(**opts)
        # What the software chose is not the analyst's stance (Copilot/DEFAULTS_PRINCIPLES.md); what the caller gave is.
        for key, entry in decomp.stance.items():
            if key not in kwargs:
                entry['source'] = 'recommended'
        return decomp

    def quick_decomposition(self, num_components=None, ranks=None, **kwargs):
        """ssd.quick_decomposition(num_components=None, proportions=None, xr_peakpositions=None, ranks=None, num_plates=None, **kwargs)

        Performs a quick decomposition of the SEC-SAXS data.

        Use when: you want to decompose trimmed and corrected SEC-SAXS data into components (elution curves and scattering profiles).

        See also: `Nontrivial Decomposition <https://biosaxs-dev.github.io/molass-tutorial/chapters/10/nontrivial.html>`_

        Three decomposition algorithms are available, selected by keyword:

        1. **Default** (no extra keywords) — greedy peak-recognition.
        2. **Proportional** (``proportions``) — area-ratio slicing.
        3. **Positioned** (``xr_peakpositions``) — peaks pinned to specified frame positions.
           ``num_components`` must equal their number. Either the detected peaks
           (``recommend_decomposition_options()['xr_peakpositions']``) or the ones the XR/UV mapping
           also sees (``get_confirmed_peaks().confirmed_positions``) can be passed; for well separated
           peaks the confirmed ones are the safer start.
        ``proportions`` and ``xr_peakpositions`` are mutually exclusive.

        Parameters
        ----------
        num_components : int, optional
            Specifies the number of components which also implies the SVD rank
            used to denoise the matrix data.

        ranks : list of int, optional
            Specifies the ranks to be used for XR data, one per component (``[2]`` for a
            single component with an interparticle effect). Applied with
            :meth:`~molass.LowRank.Decomposition.Decomposition.update_xr_ranks` (molass-library#380);
            a list whose length differs from the number of components raises ``ValueError``.
            Default: rank 1 for every component.

        @@QUICK_OPTIONS@@

        Returns
        -------
        decomposition : Decomposition
            A Decomposition object which contains the decomposition result.
        """
        
        if getattr(self, 'trimmed', False) and not getattr(self, 'is_corrected', True):
            import warnings
            warnings.warn(
                "quick_decomposition() was called on trimmed data whose baseline is not corrected. The pipeline of the recipes and of the "
                "tutorials corrects first, and the results differ (one start scored SV -100 here and 73 corrected, molass-library#406): "
                "use ssd.trimmed_copy().corrected_copy().quick_decomposition(...). Keep the uncorrected data for "
                "optimize_rigorously(trimmed_ssd=...).", UserWarning, stacklevel=2)
        debug = kwargs.get('debug', False)
        # Validate kwargs to catch typos early (issue #64); the accepted names live in LowRank/QuickOptions.py (#301)
        from molass.LowRank.QuickOptions import check_known_kwargs
        check_known_kwargs(kwargs, stacklevel=3)
        if debug:
            import molass.LowRank.QuickImplement
            reload(molass.LowRank.QuickImplement)
        from molass.LowRank.QuickImplement import make_decomposition_impl

        # Guide users toward detect_peaks() when num_components is hardcoded
        proportions = kwargs.get('proportions', None)
        xr_peakpositions = kwargs.get('xr_peakpositions', None)
        if num_components is not None and proportions is None and xr_peakpositions is None:
            import logging
            logger = logging.getLogger(__name__)
            try:
                detected = self.xr.detect_peaks()
                if len(detected) != num_components:
                    logger.info(
                        "num_components=%d was specified, but detect_peaks() found %d peaks at %s. "
                        "Consider using xr_peakpositions=ssd.xr.detect_peaks() instead.",
                        num_components, len(detected), list(detected)
                    )
            except Exception:
                pass  # detect_peaks may fail on edge cases; don't block decomposition

        rgcurve = kwargs.pop('rgcurve', None)
        from molass.Global.Quiet import suppress_if_quiet
        with suppress_if_quiet(debug=debug):
            result = make_decomposition_impl(self, num_components, **kwargs)
            if rgcurve is not None:
                result._rgcurve = rgcurve
            if ranks is not None:
                result.update_xr_ranks(list(ranks))     # raises ValueError if its length differs from the number of components (#380)
            return result

    from molass.LowRank.QuickOptions import fill_doc as _fill_quick_doc
    quick_decomposition.__doc__ = _fill_quick_doc(quick_decomposition.__doc__)
    del _fill_quick_doc

    def rigorous_decomposition(self, num_components=None, ranks=None, **kwargs):
        """ssd.rigorous_decomposition(num_components=None, proportions=None, ranks=None, num_plates=None, **kwargs)

        Performs a rigorous decomposition of the SEC-SAXS data.

        Parameters
        ----------
        num_components : int, optional
            Specifies the number of components which also implies the SVD rank
            used to denoise the matrix data.

        proportions : list of float, optional
            Specifies the proportions to be used for XR data.

        ranks : list of int, optional
            Specifies the ranks to be used for XR data.

        num_plates : int, optional
            Specifies the number of theoretical plates to be used for the optimization constraint.

        Returns
        -------
        decomposition : Decomposition
            A Decomposition object which contains the decomposition result.
        """
        
        debug = kwargs.get('debug', False)
        if debug:
            import molass.Rigorous.RigorousImplement
            reload(molass.Rigorous.RigorousImplement)
        from molass.Rigorous.RigorousImplement import make_rigorous_decomposition_impl

        return make_rigorous_decomposition_impl(self, num_components, **kwargs)

    def inspect_ip_effect(self, debug=False):
        """ssd.inspect_ip_effect()
        Inspects the inter-particle effect of the SEC-SAXS data.

        Parameters
        ----------
        debug : bool, optional
            If True, enables debug mode for more verbose output.

        Returns
        -------
        ip_effect_info : IpEffectInfo
            An IpEffectInfo object which contains the inspection result.
        """
        if debug:
            import molass.InterParticle.IpEffectInspect
            reload(molass.InterParticle.IpEffectInspect)
        from molass.InterParticle.IpEffectInspect import _inspect_ip_effect_impl
        return _inspect_ip_effect_impl(self, debug=debug)

    def get_uv_device_id(self):
        """ssd.get_uv_device_id()
        Returns the UV device ID from the beamline information.

        Parameters
        ----------
        None

        Returns
        -------
        uv_device_id : str or None
            The UV device ID from the beamline information.
            If the beamline information is not available, returns None.
        """
        if self.beamline_info is None:
            return None
        else:
            return self.beamline_info.uv_device_id

    def get_beamline_name(self):
        """ssd.get_beamline_name()
        Returns the beamline name from the beamline information.

        Parameters
        ----------
        None

        Returns
        -------
        beamline_name : str or None
            The beamline name from the beamline information.
            If the beamline information is not available, returns None.
        """
        if self.beamline_info is None:
            return None
        else:
            return self.beamline_info.name

    def get_data_info(self):
        """ssd.get_data_info()

        Returns a machine-readable summary of the dataset characteristics.
        Useful for automated diagnostics: an AI agent can call this to understand
        the data without reading plots.

        Returns
        -------
        info : DataInfo (namedtuple)
            A namedtuple with the following fields:

            - ``n_xr_frames`` (int or None): Number of XR frames
            - ``n_uv_frames`` (int or None): Number of UV frames
            - ``uv_peak_wavelength`` (float or None): Wavelength (nm) of max absorbance at the XR peak frame
            - ``uv_pickat`` (float or None): Current UV pickat setting (default 280 nm)
            - ``uv_monitor`` (float or None): Alias for ``uv_pickat`` (monitoring wavelength)
            - ``xr_peak_frame`` (int or None): Frame index of the XR elution peak
            - ``is_trimmed`` (bool): Whether the data has been trimmed
            - ``pickat_mismatch`` (bool): True if uv_peak_wavelength differs from uv_pickat by >5 nm
            - ``has_negative_xr_regions`` (bool): True if anomalous frames are detected
              (Tier 1: column-sum neg_depth > 3%, OR Tier 2: baseline self-test p < 0.01),
              indicating that ``set_anomaly_mask()`` should be called
            - ``negative_xr_fraction`` (float or None): Fraction of XR frames with negative recognition-curve values
            - ``baseline_selftest_p`` (float or None): p-value from the baseline self-test
              (Wilcoxon signed-rank). Low values (< 0.01) indicate buffer-frame contamination.
              None if XR data is absent.

        Examples
        --------
        >>> info = ssd.get_data_info()
        >>> print(info)
        >>> if info.pickat_mismatch:
        ...     print(f"Consider using uv_monitor={info.uv_peak_wavelength:.0f}")
        >>> if info.has_negative_xr_regions:
        ...     print("Call ssd.set_anomaly_mask() before corrected_copy()")
        """
        from collections import namedtuple
        DataInfo = namedtuple('DataInfo', [
            'n_xr_frames', 'n_uv_frames',
            'uv_peak_wavelength', 'uv_pickat', 'uv_monitor',
            'xr_peak_frame', 'is_trimmed', 'pickat_mismatch',
            'has_negative_xr_regions', 'negative_xr_fraction',
            'baseline_selftest_p',
        ])

        n_xr_frames = self.xr.M.shape[1] if self.xr is not None else None
        n_uv_frames = self.uv.M.shape[1] if self.uv is not None else None

        xr_peak_frame = None
        uv_peak_wl = None
        uv_pickat = None
        pickat_mismatch = False
        has_negative_xr = False
        negative_xr_frac = None
        selftest_p = None

        if self.xr is not None:
            xr_icurve = self.xr.get_recognition_curve()
            xr_peak_frame = int(xr_icurve.x[np.argmax(xr_icurve.y)])
            # Anomaly detection: use matrix column-sum (sum over all q-rows).
            # The single-row icurve has noise-level negatives in all datasets;
            # the full-sum amplifies real anomalous dips above noise.
            xr_colsum = self.xr.M.sum(axis=0)
            neg_depth = abs(xr_colsum.min()) / xr_colsum.max() if xr_colsum.max() > 0 else 0
            negative_xr_frac = float(np.mean(xr_colsum < 0))
            has_negative_xr = neg_depth > 0.03  # Tier 1: dip >3% of peak height

            # Tier 2: baseline self-test (catches subtle cases like ATP).
            # Compare per-q-row negative fraction in peak region:
            # buffer-mean-flat baseline vs endpoint-linear baseline.
            # If using buffer info makes things worse, buffer frames are contaminated.
            selftest_p = _baseline_selftest(self.xr.M, xr_icurve)
            if not has_negative_xr and selftest_p is not None:
                has_negative_xr = selftest_p < 0.01

        if self.uv is not None:
            uv_pickat = self.uv.pickat
            # Find the wavelength of max absorbance at the XR peak frame
            if xr_peak_frame is not None:
                mapping = self.get_mapping()
                uv_icurve = mapping.uv_curve
                uv_frame = mapping.get_mapped_index(
                    xr_peak_frame, xr_icurve.x, uv_icurve.x)
                spectrum = self.uv.M[:, uv_frame]
                uv_peak_wl = float(self.uv.wavelengths[np.argmax(spectrum)])
            else:
                # No XR data; use UV peak frame directly
                uv_elution = self.uv.M.sum(axis=0)
                uv_peak_frame = np.argmax(uv_elution)
                spectrum = self.uv.M[:, uv_peak_frame]
                uv_peak_wl = float(self.uv.wavelengths[np.argmax(spectrum)])

            if uv_peak_wl is not None and uv_pickat is not None:
                # Only flag mismatch when absorbance peak is ABOVE pickat wavelength.
                # Peak below pickat (e.g., 230 nm peptide bond vs 280 nm pickat) is normal for proteins.
                # Peak above pickat (e.g., 290 nm nucleotide vs 280 nm) signals a non-standard sample.
                pickat_mismatch = (uv_peak_wl - uv_pickat) > 5

        return DataInfo(
            n_xr_frames=n_xr_frames,
            n_uv_frames=n_uv_frames,
            uv_peak_wavelength=uv_peak_wl,
            uv_pickat=uv_pickat,
            uv_monitor=uv_pickat,
            xr_peak_frame=xr_peak_frame,
            is_trimmed=self.trimmed,
            pickat_mismatch=pickat_mismatch,
            has_negative_xr_regions=has_negative_xr,
            negative_xr_fraction=negative_xr_frac,
            baseline_selftest_p=selftest_p,
        )

    def export(self, folder, prefix=None, fmt='%.18e', xr_only=False, uv_only=False):
        """ssd.export(folder, prefix=None, fmt='%.18e', xr_only=False, uv_only=Fals)

        Exports the data to a file.

        Parameters
        ----------
        folder : str
            Specifies the folder path where the data will be exported.

        prefix : str, optional
            Specifies the filename prefix to be used for the exported data.
            If it is None, "PREFIX_" will be used.

        fmt : str, optional
            Specifies the format to be used for the exported data.
            The default is '%.18e'.

        xr_only : bool, optional
            If True, only export XR data.

        uv_only : bool, optional
            If True, only export UV data.            

        Returns
        -------
        filepath : str
            The full path of the exported file.
        """
        from molass.DataUtils.ExportSsd import export_ssd_impl
        uv_device_id = self.get_uv_device_id()
        return export_ssd_impl(self, folder=folder, prefix=prefix, fmt=fmt, uv_device_id=uv_device_id, xr_only=xr_only, uv_only=uv_only)
    
    def plot_varied_decompositions(self, proportions, rgcurve=None, best=None, debug=False):
        """ssd.plot_varied_decompositions(proportions, **kwargs)

        Plots a set of varied decompositions.

        Parameters
        ----------
        proportions : list of float
            A list of proportions to be used for the varied decompositions.

        rgcurve : object, optional
            A reference to the RG curve to be used for the plot.

        best : int, optional
            number of best results to be highlighted.

        debug : bool, optional
            If True, enables debug mode.

        Returns
        -------
        result : PlotResult
            A PlotResult object which contains the following attributes.

            fig: Figure
            axes: Axes
        """
        if debug:
            import molass.Decompose.VaryUtils
            reload(molass.Decompose.VaryUtils)
        from molass.Decompose.VaryUtils import _plot_varied_decompositions_impl
        xr_icurve = self.xr.get_icurve()
        return _plot_varied_decompositions_impl(xr_icurve, proportions, rgcurve=rgcurve, best=best, debug=debug)
    
    def get_spectral_vectors(self):
        """ssd.get_spectral_vectors()
        Returns the spectral vectors for XR and UV data.

        Parameters
        ----------
        None

        Returns
        -------
        spectral_vectors : list of np.ndarray
            A list of two numpy arrays which contain the spectral vectors for XR and UV data.
        """
        if self.uv is None:
            # temporary work-around for the case without UV data
            return [self.xr.qv, self.xr.qv]
        else:
            return [self.xr.qv, self.uv.wv]