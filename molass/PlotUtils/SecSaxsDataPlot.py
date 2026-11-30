"""
    PlotUtils.SecSaxsDataPlot.py

    Copyright (c) 2025, SAXS Team, KEK-PF
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from molass.PlotUtils.MatrixPlot import simple_plot_3d

def plot_3d_impl(ssd, xr_only=False, uv_only=False, **kwargs):
    matrixplot_kwargs = {}
    title = kwargs.pop('title', None)
    with_2d_section_lines = kwargs.pop('with_2d_section_lines', False)
    if with_2d_section_lines:
        mapping = ssd.get_mapping()
        xr_curve = mapping.xr_curve
        uv_curve = mapping.uv_curve
        alpha = 0.4
    else:
        alpha = 1
    matrixplot_kwargs['cmap'] = 'coolwarm'
    matrixplot_kwargs['alpha'] = alpha
    matrixplot_kwargs['view_init'] = kwargs.get('view_init', {})
    matrixplot_kwargs['view_arrows'] = kwargs.get('view_arrows', False)
    wide_margin_layout = kwargs.get('wide_margin_layout', False)

    if xr_only or uv_only:
        ncols = 1
        figsize = (6,5)
    else:
        ncols = 2
        figsize = (12,5)
    
    if wide_margin_layout:
        fig = plt.figure(figsize=figsize)
        gs = GridSpec(1,9)
        axs0 = fig.add_subplot(gs[0, 0])
        axs4 = fig.add_subplot(gs[0, 4])
        axs8 = fig.add_subplot(gs[0, 8])
        for ax in [axs0, axs4, axs8]:
            ax.set_axis_off()
        axes = [fig.add_subplot(gs[0,1:4], projection='3d'), fig.add_subplot(gs[0,5:8], projection='3d')]
    else:
        fig, axes = plt.subplots(ncols=ncols, figsize=figsize, subplot_kw=dict(projection='3d'))

    if title is not None:
        fig.suptitle(title)

    labelkwarg = dict(fontsize=9)
    tickkwarg = dict(labelsize=9)

    if uv_only:
        ax1 = axes
        ax2 = None
    elif xr_only:
        ax1 = None
        ax2 = axes
    else:
        ax1, ax2 = axes

    if ax1 is not None:
        ax1.set_title("UV")
        uv = ssd.uv
        if uv is not None:
            ax1.set_xlabel("wavelength", **labelkwarg)
            ax1.set_ylabel("frames", **labelkwarg)
            ax1.set_zlabel("absorbance", **labelkwarg)
            simple_plot_3d(ax1, uv.M, x=uv.iv, y=uv.jv, **matrixplot_kwargs)
            for axis in [ax1.xaxis, ax1.yaxis, ax1.zaxis]:
                axis.set_tick_params(**tickkwarg)

        if with_2d_section_lines:   
            uv_x, uv_y = uv_curve.get_xy()
            ww = np.ones(len(uv_x)) * 280
            ax1.plot(ww, uv_x, uv_y, color='green', label="280 nm section line")

            m = xr_curve.get_max_i()
            n = mapping.get_mapped_index(m, xr_curve.x, uv_curve.x)
            uv_jcurve = ssd.uv.get_jcurve(j=n)
            ff = np.ones(len(uv_jcurve.x)) * n
            ax1.plot(uv_jcurve.x, ff, uv_jcurve.y, color="cyan", label="UV Absorbance at j=%d" % n)

            ax1.legend()

    if ax2 is not None:
        ax2.set_title("XR (X-ray)")
        xr = ssd.xr
        if xr is not None:
            ax2.set_xlabel("Q", **labelkwarg)
            ax2.set_ylabel("frames", **labelkwarg)
            ax2.set_zlabel("scattering", **labelkwarg)
            simple_plot_3d(ax2, xr.M, x=xr.iv, y=xr.jv, **matrixplot_kwargs)
            for axis in [ax2.xaxis, ax2.yaxis, ax2.zaxis]:
                axis.set_tick_params(**tickkwarg)

        if with_2d_section_lines:     
            xr_x, xr_y = xr_curve.get_xy()
            qq = np.ones(len(xr_x)) * 0.02
            ax2.plot(qq, xr_x, xr_y, color='green', label=r"0.02 $\AA^{-1}$ section line")
            xr_jcurve = ssd.xr.get_jcurve(j=m)
            ff = np.ones(len(xr_jcurve.x)) * m
            ax2.plot(xr_jcurve.x, ff, xr_jcurve.y, color="orange", alpha=0.5, label="XR Scattering at j=%d" % m)

            ax2.legend()

    fig.tight_layout()

    from molass.PlotUtils.PlotResult import PlotResult
    return PlotResult(fig, (ax1, ax2))

def plot_compact_xr_only_impl(ssd, **kwargs):
    """The XR panels of ``plot_compact`` for data without UV (no mapping exists): the elution and the scattering at its peak."""
    from molass.PlotUtils.TrimmingPlot import ij_from_slice
    from molass.Global.Options import get_molass_options
    from molass.DataObjects.Curve import Curve

    title = kwargs.pop('title', None)
    baseline = kwargs.pop('baseline', False)
    moment_lines = kwargs.pop('moment_lines', False)
    debug = kwargs.pop('debug', False)
    trim = ssd.make_trimming()

    if get_molass_options('elution_recognition') == 'sum':
        xr_curve = ssd.xr.get_recognition_curve()
        xr_label = "XR Elution (sum)"
    else:
        xr_curve = ssd.xr.get_icurve()
        xr_label = "XR Elution at Q=0.02"
    x = xr_curve.x
    xr_max_x, _ = xr_curve.get_max_xy()

    fig = plt.figure(figsize=(12, 5))
    if title is not None:
        fig.suptitle(title)
    gs = GridSpec(1, 2)

    ax1 = fig.add_subplot(gs[0, 0])
    ax1.plot(x, xr_curve.y, color="orange", alpha=0.5, label=xr_label)
    if baseline:
        if get_molass_options('elution_recognition') == 'sum':
            from molass.Baseline.BaselineUtils import get_xr_baseline_func
            compute_bl = get_xr_baseline_func(ssd.xr.get_baseline_method())
            bl_y = compute_bl(xr_curve.x, xr_curve.y, moment=ssd.xr.get_moment())
            xr_baseline = Curve(xr_curve.x, bl_y, type='i')
        else:
            xr_baseline = ssd.xr.get_ibaseline(debug=False)
        ax1.plot(xr_baseline.x, xr_baseline.y, color='red', label="XR Baseline")
    from molass.PlotUtils.AnomalyBands import draw_anomaly_bands_for_ssd
    draw_anomaly_bands_for_ssd(ax1, None, ssd)
    ymin, ymax = ax1.get_ylim()
    ax1.set_ylim(ymin, ymax * 1.2)
    i, j = ij_from_slice(trim.xr_slices[1])
    ax1.axvspan(*x[[i, j]], color='green', alpha=0.1)
    ax1.axvline(xr_max_x, color='yellow')
    ax1.set_xlabel("Frame Index for X-ray")
    moment = None
    if moment_lines:
        moment = xr_curve.get_moment()
        xmin, xmax = ax1.get_xlim()
        for n in [1, 2, 3]:
            i, j = moment.get_nsigma_points(n)
            label = r'XR n-$\sigma$ bounds' if n == 1 else None
            for k in (i, j):
                if xmin <= xr_curve.x[k] <= xmax:
                    ax1.axvline(xr_curve.x[k], color='gray', linestyle=':', alpha=0.5, label=label)
                    label = None
    ax1.legend()

    m = min(max(xr_curve.get_max_i(), 0), ssd.xr.M.shape[1] - 1)
    ax3 = fig.add_subplot(gs[0, 1])
    ax3.set_yscale('log')
    xr_jcurve = ssd.xr.get_jcurve(j=m)
    ax3.plot(xr_jcurve.x, xr_jcurve.y, color="orange", alpha=0.5, label="XR Scattering at j=%d" % m)
    i, j = ij_from_slice(trim.xr_slices[0])
    ax3.axvspan(*xr_jcurve.x[[i, j]], color='green', alpha=0.1)
    ax3.axvline(0.02, color='yellow')
    ax3.set_xlabel(r"Q ($\AA^{-1}$)")
    ax3.legend()

    fig.tight_layout()
    if debug:
        plt.show()

    from molass.PlotUtils.PlotResult import PlotResult
    return PlotResult(fig, (ax1, None, ax3),
                      uv_ax=None, mapping=None, xr_curve=xr_curve, uv_curve=None, mp_curve=None,
                      moment=moment, uv_pickat=None, uv_peak_wavelength=None, xr_peak_frame=m)

def plot_compact_impl(ssd, **kwargs):
    if ssd.uv is None:
        return plot_compact_xr_only_impl(ssd, **kwargs)

    from molass.PlotUtils.TrimmingPlot import ij_from_slice
    from molass.PlotUtils.TwinAxesUtils import align_zero_y
    from molass.Global.Options import get_molass_options
    from molass.DataObjects.Curve import Curve

    debug = kwargs.get('debug', False)

    title = kwargs.pop('title', None)
    baseline = kwargs.pop('baseline', False)
    ratio_curve = kwargs.pop('ratio_curve', False)
    moment_lines = kwargs.pop('moment_lines', False)
    # Issue #120: aligning the zero positions of UV (twinx) and XR axes can make
    # one trace appear near-flat when their amplitudes differ. Default to
    # independent autoscaling so each trace fills its own panel faithfully.
    # Pass align_zero=True to restore the legacy shared-zero behavior.
    align_zero = kwargs.pop('align_zero', False)

    trim = ssd.make_trimming()
    mapping = ssd.get_mapping()
    uv_curve = mapping.uv_curve

    # Use the recognition curve for XR elution display (consistent with baseline)
    recognition = get_molass_options('elution_recognition')
    if recognition == 'sum':
        xr_curve = ssd.xr.get_recognition_curve()
        xr_label = "XR Elution (sum)"
    else:
        xr_curve = mapping.xr_curve
        xr_label = "XR Elution at Q=0.02"

    x = xr_curve.x
    mp_curve = mapping.get_mapped_curve(xr_curve, uv_curve, inverse_range=True, debug=debug)
    xr_max_x, xr_max_y = xr_curve.get_max_xy()
    
    fig = plt.figure(figsize=(12, 5))
    if title is not None:
        fig.suptitle(title)
    gs = GridSpec(2, 2)

    # Plot the UV and XR elution curves
    ax1 = fig.add_subplot(gs[:, 0])
    ax1.plot(x, xr_curve.y, color="orange", alpha=0.5, label=xr_label)
    axt = ax1.twinx()
    uv_ax = axt     # the twin that carries the UV elution; mouse events over the elution panel go to it
    axt.grid(False)
    uv_wl = ssd.uv.pickat
    axt.plot(mp_curve.x, mp_curve.y, linestyle=":", color="C0", label=f"mapped UV Elution at wavelength={uv_wl}")

    if baseline:
        uv_baseline = ssd.uv.get_ibaseline(debug=False)
        if recognition == 'sum':
            # Compute 1D baseline for the recognition curve (fast)
            from molass.Baseline.BaselineUtils import get_xr_baseline_func
            method = ssd.xr.get_baseline_method()
            compute_bl = get_xr_baseline_func(method)
            bl_y = compute_bl(xr_curve.x, xr_curve.y, moment=ssd.xr.get_moment())
            xr_baseline = Curve(xr_curve.x, bl_y, type='i')
        else:
            xr_baseline = ssd.xr.get_ibaseline(debug=False)
        mp_baseline = mapping.get_mapped_curve(xr_baseline, uv_baseline, inverse_range=True, debug=False)
        ax1.plot(xr_baseline.x, xr_baseline.y, color='red', label="XR Baseline")
        axt.plot(mp_baseline.x, mp_baseline.y, ls=':', color='red', label="UV Baseline")
        axt.legend(loc="center left")

    # Anomaly exclusion bands — consistent with plot_components() and MplMonitor
    from molass.PlotUtils.AnomalyBands import draw_anomaly_bands_for_ssd
    draw_anomaly_bands_for_ssd(ax1, axt, ssd)

    if align_zero:
        align_zero_y(ax1, axt)

    ymin, ymax = ax1.get_ylim()
    ax1.set_ylim(ymin, ymax * 1.2)
    i, j = ij_from_slice(trim.xr_slices[1])
    ax1.axvspan(*x[[i,j]], color='green', alpha=0.1)
    ax1.axvline(xr_max_x, color='yellow')
    ax1.set_xlabel("Frame Index for X-ray")    

    if ratio_curve:
        axt = ax1.twinx()
        axt.grid(False)
        ratio_curve = mapping.compute_ratio_curve(mp_curve=mp_curve, debug=debug)
        axt.plot(*ratio_curve.get_xy(), color="C2", alpha=0.5, label="UV/XR Ratio")
        ymin, ymax = axt.get_ylim()
        axt.set_ylim(0, ymax * 1.2)
        axt.legend(loc="center left")

    if moment_lines:
        moment = xr_curve.get_moment()
        xmin, xmax = ax1.get_xlim()
        for n in [1, 2, 3]:
            i, j = moment.get_nsigma_points(n)
            xi = xr_curve.x[i]
            xj = xr_curve.x[j]
            label= r'XR n-$\sigma$ bounds' if n == 1 else None
            labeled = False
            if xi >= xmin:
                ax1.axvline(xi, color='gray', linestyle=':', alpha=0.5, label=label)
                labeled = True
            if xj <= xmax:
                if labeled:
                    label = None
                ax1.axvline(xj, color='gray', linestyle=':', alpha=0.5, label=label)
    else:
        moment = None

    ax1.legend()

    # Plot the UV spectral curve
    ax2 = fig.add_subplot(gs[0, 1])
    m = xr_curve.get_max_i()
    n = mapping.get_mapped_index(m, xr_curve.x, uv_curve.x)
    # m/n come from mapping's cached curves, which can be stale (e.g. a wider
    # domain) relative to ssd's current matrices after re-trimming -- clamp so a
    # stale index degrades to the nearest valid frame instead of raising (#286)
    m = min(max(m, 0), ssd.xr.M.shape[1] - 1)
    n = min(max(n, 0), ssd.uv.M.shape[1] - 1)
    uv_jcurve = ssd.uv.get_jcurve(j=n)
    ax2.plot(uv_jcurve.x, uv_jcurve.y, color="C0", label="UV Absorbance at j=%d" % n)
    uv_jslice = trim.uv_slices[0]
    i, j = ij_from_slice(uv_jslice)
    ax2.axvspan(*uv_jcurve.x[[i,j]], color='green', alpha=0.1)
    ax2.axvline(uv_wl, color='yellow')  # pickat wavelength
    uv_peak_wavelength = float(uv_jcurve.x[np.argmax(uv_jcurve.y)])
    if (uv_peak_wavelength - uv_wl) > 5:
        # Peak above pickat signals a non-standard sample (e.g., 290 nm nucleotide)
        ax2.axvline(uv_peak_wavelength, color='red', linestyle='--', alpha=0.7,
                    label=f"peak at {uv_peak_wavelength:.0f} nm")
    ax2.set_xlabel("Wavelength (nm)")
    ax2.legend()

    # Plot the XR spectral curve
    ax3 = fig.add_subplot(gs[1, 1])
    ax3.set_yscale('log')

    xr_jcurve = ssd.xr.get_jcurve(j=m)
    ax3.plot(xr_jcurve.x, xr_jcurve.y, color="orange", alpha=0.5, label="XR Scattering at j=%d" % m)
    xr_jslice = trim.xr_slices[0]
    i, j = ij_from_slice(xr_jslice)
    ax3.axvspan(*xr_jcurve.x[[i,j]], color='green', alpha=0.1)
    ax3.axvline(0.02, color='yellow')  # Assuming xr_max_x is the Q value of interest
    ax3.set_xlabel(r"Q ($\AA^{-1}$)")
    ax3.legend()

    fig.tight_layout()

    if debug:
        plt.show()

    from molass.PlotUtils.PlotResult import PlotResult
    return PlotResult(fig, (ax1, ax2, ax3),
                      uv_ax=uv_ax,
                      mapping=mapping, xr_curve=xr_curve, uv_curve=uv_curve, mp_curve=mp_curve,
                      moment=moment,
                      uv_pickat=uv_wl,
                      uv_peak_wavelength=uv_peak_wavelength,
                      xr_peak_frame=m)