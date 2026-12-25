"""
    PlotUtils.DecompositionPlot.py
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Rectangle
from molass_legacy.GuinierAnalyzer.SimpleGuinier import SimpleGuinier

ALLOWED_KEYS = {
    'pairedranges', 'rgcurve', 'title', 'row_labels', 'colorbar', 'debug', 'fig', 'axes',
    'rg_score_threshold', 'rg_marker_size', 'rg_cmap', 'rg_alpha_by_score',
    'rg_alpha_power', 'rg_ylim',
}

def _draw_anomaly_bands(decomposition, xr_ax, uv_ax):
    """Draw shaded vertical bands on XR and UV elution panels for anomalous frames.

    Delegates to the shared AnomalyBands utility for consistent appearance
    across plot_compact(), plot_components(), and MplMonitor.
    """
    from molass.PlotUtils.AnomalyBands import draw_anomaly_bands_for_ssd
    draw_anomaly_bands_for_ssd(xr_ax, uv_ax, decomposition.ssd)

def create_axes(fig, row_titles=["UV", "XR"], row_labels=True):
    """Create the 2x3 axes grid.

    With ``row_labels=False`` the leftmost label column (``row_titles``) is dropped.
    """
    offset = 1 if row_labels else 0
    gs = GridSpec(2, 9 + offset)
    if row_labels:
        for i, name in enumerate(row_titles):
            ax = fig.add_subplot(gs[i,0])
            ax.set_axis_off()
            ax.text(0.8, 0.5, name, va="center", ha="center", fontsize=20)
    axes = []
    for i in range(2):
        axis_row = []
        for j in range(3):
            start = offset+3*j
            ax = fig.add_subplot(gs[i,start:start+3])
            axis_row.append(ax)
        axes.append(axis_row)
    return np.array(axes)

def make_title_text(ssd, model=None, method_label=None, dataset=None, xr_ranks=None):
    """Compose a suptitle identifying the dataset, the model and how the result was made.

    ``dataset`` overrides the name derived from ``ssd.datafiles`` (the folder name).
    ``xr_ranks`` (per-component XR ranks) is shown as ``ranks: 1,2,1`` only when some
    component has a rank other than 1, so the default (all rank 1) title is unchanged.
    """
    parts = []
    if dataset is None:
        datafiles = getattr(ssd, 'datafiles', None)
        if datafiles:
            import os
            dataset = os.path.basename(os.path.dirname(os.path.abspath(datafiles[0])))
    if dataset:
        parts.append(dataset)
    if model:
        parts.append(f"model: {str(model).upper()}")
    if method_label:
        parts.append(f"method: {method_label}")
    if xr_ranks is not None and any(int(r) != 1 for r in xr_ranks):
        parts.append("ranks: " + ",".join(str(int(r)) for r in xr_ranks))
    return " | ".join(parts)

def make_auto_title(decomposition):
    """Build the default suptitle of ``plot_components`` for a Decomposition."""
    return make_title_text(decomposition.ssd,
                           getattr(decomposition, 'model', None),
                           getattr(decomposition, 'method_label', None),
                           xr_ranks=getattr(decomposition, 'xr_ranks', None))

RG_RELEVANT_SCORE = 0.5     # data Rg points with a score below this do not set the Rg axis limits (#459)
RG_MIN_RELEVANT_POINTS = 3
RG_TOP_MARGIN = 2.0         # blank room above the Rg points: the legend and the elution peak are drawn there (#459)

def rg_axis_top(rg_values, scores, model_rg=None, score=RG_RELEVANT_SCORE, margin=RG_TOP_MARGIN):
    """Upper limit of the Rg axis of the elution plot, or ``None`` when too few points are relevant.

    The autoscale of all Rg points is dominated by the noisy off-peak ones (they reach the cap of the estimator, 100,
    for a compact peak on a long baseline: 0-140 for a component of Rg 11.4, #459). The limit is ``margin`` times the
    larger of the maximum of the model Rg and the 95th percentile of the data Rg whose score is at least ``score``."""
    rg_values = np.asarray(rg_values, dtype=float)
    scores = np.asarray(scores, dtype=float)
    good = rg_values[(scores >= score) & np.isfinite(rg_values)]
    model = np.array([]) if model_rg is None else np.asarray(model_rg, dtype=float)
    model = model[np.isfinite(model)]
    if len(good) + len(model) < RG_MIN_RELEVANT_POINTS:
        return None
    top = max(np.percentile(good, 95) if len(good) else 0.0, model.max() if len(model) else 0.0)
    return margin * top if top > 0 else None

def plot_elution_curve(ax, icurve, ccurves, title=None, ylabel=None, rgcurve=None, **kwargs):
    if title is not None:
        ax.set_title(title)
    ax.set_xlabel("Frames")
    if ylabel is not None:
        ax.set_ylabel(ylabel)
    x, y = icurve.get_xy()
    ax.plot(x, y, color='gray', alpha=0.5, label="data")
    recognition_curve = kwargs.get('recognition_curve', None)
    if recognition_curve is not None:
        rx, ry = recognition_curve.get_xy()
        max_abs_y = np.max(np.abs(y))
        max_abs_ry = np.max(np.abs(ry))
        scale = max_abs_y / max_abs_ry if max_abs_ry > 0 else 1.0
        ax.plot(rx, ry * scale, color='blue', alpha=0.3, linewidth=0.8, label="recognition (scaled)")
    proportions = kwargs.get('proportions', None)
    cy_list = []
    for i, c in enumerate(ccurves):
        cx, cy = c.get_xy()
        p = "" if proportions is None else " (%.3g)" % proportions[i]
        ax.plot(cx, cy, ":", label="component-%d" % (i+1) + p)
        cy_list.append(cy)
    ty = np.sum(cy_list, axis=0)
    ax.plot(x, ty, color='red', alpha=0.3, label="component total")
    ax.legend()

    colorbar = kwargs.get('colorbar', False)
    reconstructed_rgcurve = kwargs.get('reconstructed_rgcurve', None)
    if rgcurve is None:
        axt = None
    else:
        # Issue #121: defaults chosen for visibility — low-score points should be
        # discernible (was: cmap='YlGn' + s=3 made low-score points nearly
        # invisible and made overlapping high-confidence dots near the peak look
        # sparse). Override via kwargs if needed.  rg_alpha_by_score=True takes
        # the opposite stance deliberately: it fades low-score points toward
        # transparent via the alpha channel (rather than relying on hue alone),
        # so insignificant points recede instead of competing visually with
        # high-confidence ones.
        rg_score_threshold = kwargs.get('rg_score_threshold', None)
        rg_marker_size = kwargs.get('rg_marker_size', 12)
        rg_cmap = kwargs.get('rg_cmap', 'YlGn')
        rg_alpha_by_score = kwargs.get('rg_alpha_by_score', True)
        rg_alpha_power = kwargs.get('rg_alpha_power', 2)

        axt = ax.twinx()
        axt.set_ylabel("$R_g$")
        cm = plt.get_cmap(rg_cmap)
        x_ = rgcurve.frames
        rg_y = rgcurve.rgvalues
        rg_c = rgcurve.scores
        if rg_score_threshold is not None:
            mask = rg_c >= rg_score_threshold
            x_ = x_[mask]; rg_y = rg_y[mask]; rg_c = rg_c[mask]
        axt.grid(False)
        if rg_alpha_by_score:
            rgba = cm(np.clip(rg_c, 0, 1))
            # alpha = score ** power: power=1 is linear (score 0.3 -> alpha 0.3);
            # power>1 suppresses low-mid scores faster while score=1 always stays
            # alpha=1, since 1**power == 1 regardless of power.
            rgba[:, 3] = np.clip(rg_c, 0, 1) ** rg_alpha_power
            sc = axt.scatter(x_, rg_y, c=rgba, s=rg_marker_size, label="Rg (data)")
        else:
            sc = axt.scatter(x_, rg_y, c=rg_c, s=rg_marker_size, cmap=cm, label="Rg (data)")
        
        if reconstructed_rgcurve is not None:
            rx_ = reconstructed_rgcurve.frames
            ry_ = reconstructed_rgcurve.rgvalues
            axt.plot(rx_, ry_, color='red', linewidth=1.5, alpha=0.7, label="Rg (model)")

        axt.legend(fontsize=7, loc='upper right')

        if colorbar and not rg_alpha_by_score:
            # Explicit RGBA colors (rg_alpha_by_score=True) aren't a scalar
            # mappable, so there's no meaningful colorbar to draw for them.
            ax.fig.colorbar(sc, ax=axt, label="$R_g$ Quality", location='bottom')
        ymin, ymax = axt.get_ylim()
        rg_ylim = kwargs.get('rg_ylim', None)
        if rg_ylim is not None:
            axt.set_ylim(*rg_ylim)
        else:
            top = rg_axis_top(rgcurve.rgvalues, rgcurve.scores,
                              None if reconstructed_rgcurve is None else reconstructed_rgcurve.rgvalues)
            axt.set_ylim(min(0, ymin), top if top is not None else ymax*1.5)
    return axt

def rank1_rgs_for_legend(decomposition):
    """``{component: rank-1 Rg}`` for the rank-2 components, so the legend shows both values (Rg inflation caveat, molass-library#496)."""
    ranks = decomposition.xr_ranks or []
    if not any(int(r) == 2 for r in ranks):
        return {}
    rg1 = decomposition._rank1_rgs()
    return {k: rg1[k] for k, r in enumerate(ranks) if int(r) == 2}


def make_guinier_plot(ax, qv, xr_components, title=None, rg_rank1=None):
    """
    Create a Guinier plot. ``rg_rank1`` (``{component: Rg}``) adds the rank-1 value to the legend of those components.
    """
    if title is not None:
        ax.set_title(title)
    ax.set_xlabel(r"$Q^2$")
    ax.set_ylabel(r"$\log(I) - I_0$")

    sg_list = []
    for i, xr_component in enumerate(xr_components):
        sg = xr_component.get_guinier_object()
        pv = sg.y_
        sg_list.append(sg)
        if sg.guinier_start is None:
            # known, expected failure mode: no Guinier-valid signal in this
            # component (all estimators in RgEstimator's fallback chain gave
            # up) -- not an unexpected error, so skip without logging noise.
            continue
        try:
            start = sg.guinier_start
            stop = sg.guinier_stop
            for j, slice_ in enumerate([slice(0, int(stop*1.2)), slice(start, stop)]):
                qv2 = qv[slice_]**2
                logy = np.log(pv[slice_])
                color = 'gray' if j == 0 else 'C%d'%(i)
                alpha = 0.5 if j == 0 else 1
                label = None if j == 0 else r"component-%d, $R_g=%.3g$" % (i+1, sg.Rg)
                if label is not None and rg_rank1 and i in rg_rank1:
                    label += " (rank 1: %.3g)" % rg_rank1[i]
                if j == 0:
                    ax.plot(qv2, logy - np.log(sg.Iz), ":", color=color, alpha=alpha, label=label)
                else:
                    slope = -sg.Rg**2/3
                    gy = qv2 * slope
                    ax.plot(qv2, gy, color=color, alpha=alpha, label=label)
        except Exception as e:
            print(f"make_guinier_plot: Error processing component {i+1}: {e}")

    ax.legend()
    return sg_list

def make_kratky_plot(ax, qv, P, sg_list, title=None):
    """
    Create a Kratky plot.
    """
    if title is not None:
        ax.set_title(title)
    ax.set_xlabel("$QR_g$")
    ax.set_ylabel(r"$(QR_g)^2 \times I(Q)/I_0$")

    for i, sg in enumerate(sg_list):
        if sg.Rg is not None:
            qrg = qv*sg.Rg
            pv = P[:,i]
            ax.plot(qrg, qrg**2*pv/sg.Iz, ":", color='C%d'%(i), label="component-%d" % (i+1))

    px = np.sqrt(3)
    py = 3/np.e
    ax.axvline(px, ls=":", color="gray")
    ax.axhline(py, ls=":", color="gray")
    ax.axhline(0, color="red", alpha=0.5)

    xmin, xmax = ax.get_xlim()
    ymin, ymax = ax.get_ylim()
    dy = (ymax - ymin)*0.01
    ax.text(px, ymin+dy, r"$ \sqrt{3} $", ha="right")
    ax.text(xmax, py+2*dy, r"$ 3/e $", ha="right")

    ax.legend()

def plot_components_impl(decomposition, **kwargs):
    debug = kwargs.get('debug', False)

    fig = kwargs.get('fig', None)
    axes = kwargs.get('axes', None)

    if fig is None:
        fig = plt.figure(figsize=(16, 8))

    if axes is None:
        axes = create_axes(fig, row_labels=kwargs.get('row_labels', False))
    else:
        axes = np.asarray(axes)
        if axes.ndim != 2 or axes.shape[0] < 2 or axes.shape[1] < 3:
            raise ValueError(
                f"axes must be a 2D array with shape (2, 3), got {axes.shape}. "
                "Use create_axes(fig) or pass axes from plt.subplots(2, 3)."
            )

    title = kwargs.get('title', 'auto')
    if title == 'auto':
        title = make_auto_title(decomposition)
        try:
            quality = decomposition.fit_quality()
            if quality['verdict'] != 'ok':
                title = f"{title} | fit quality: {quality['verdict']}"
        except Exception:
            pass    # the verdict is cosmetic here: it must not break the plot (molass-library#427)
    if title is not None:
        fig.suptitle(title)

    ax1 = axes[0,0]
    ax2 = axes[1,0]

    # UV Elution Curve
    if decomposition.uv is not None:
        plot_elution_curve(ax1, decomposition.uv_icurve, decomposition.uv_ccurves, title="UV Elution Curves", ylabel="Absorbance")

    # XR Elution Curve
    recognition_curve = decomposition.ssd.xr.get_recognition_curve()
    rgcurve = kwargs.get('rgcurve', None)
    reconstructed_rgcurve = None
    if rgcurve is not None:
        reconstructed_rgcurve = decomposition.compute_reconstructed_rgcurve(debug=debug)
    axt = plot_elution_curve(ax2, decomposition.xr_icurve, decomposition.xr_ccurves, rgcurve=rgcurve,
                             reconstructed_rgcurve=reconstructed_rgcurve,
                             recognition_curve=recognition_curve,
                             rg_score_threshold=kwargs.get('rg_score_threshold', None),
                             rg_marker_size=kwargs.get('rg_marker_size', 12),
                             rg_cmap=kwargs.get('rg_cmap', 'YlGn'),
                             rg_alpha_by_score=kwargs.get('rg_alpha_by_score', True),
                             rg_alpha_power=kwargs.get('rg_alpha_power', 2),
                             rg_ylim=kwargs.get('rg_ylim', None),
                             title="XR Elution Curves", ylabel="Scattering Intensity")

    # Paired Ranges
    pairedranges = kwargs.get('pairedranges', None)
    if pairedranges is not None:
        x = decomposition.xr_icurve.x
        mapping = decomposition.estimated_mapping
        uv_ylim = ax1.get_ylim()
        xr_ylim = ax2.get_ylim()
        for prange in pairedranges:
            color = 'powderblue' if prange.is_minor() else 'cyan'
            for (i, j) in prange:
                uv_xes = [mapping.get_mapped_x(x[k]) for k in (i, j)]
                for ax, ylim, xes in [(ax1, uv_ylim, uv_xes), (ax2, xr_ylim, x[[i,j]])]:
                    ymin, ymax = ylim
                    p = Rectangle(
                        (xes[0], ymin),     # (x,y)
                        xes[1] - xes[0],    # width
                        ymax - ymin,        # height
                        facecolor = color,
                        alpha = 0.2,
                        )
                    ax.add_patch(p)              

    # Anomaly exclusion bands — show excluded frames as shaded vertical bands
    _draw_anomaly_bands(decomposition, ax2, ax1)

    # UV Absorbance Curves
    if decomposition.uv is not None:
        ax3 = axes[0,1]
        ax3.set_title("UV Absorbance Curves")
        ax3.set_xlabel("Wavelength [nm]")
        ax3.set_ylabel("Absorbance")
        wv = decomposition.uv.wv
        uv_matrices = decomposition.get_uv_matrices(debug=debug)
        M, C, P = uv_matrices[0:3]
        for i, pv in enumerate(P.T):
            ax3.plot(wv, pv, ":", color='C%d'%(i), label="component-%d" % (i+1))
        ax3.legend()

    # XR Scattering Curves
    ax4 = axes[1,1]
    ax4.set_title("XR Scattering Curves")
    ax4.set_yscale('log')
    ax4.set_xlabel(r"Q $[\AA^{-1}]$")
    ax4.set_ylabel(r"$\log_{10}(I)$")

    qv = decomposition.xr.qv
    xr_matrices = decomposition.get_xr_matrices(debug=debug)
    M, C, P = xr_matrices[0:3]
    for i, pv in enumerate(P.T):
        ax4.plot(qv, pv, ":", color='C%d'%(i), label="component-%d" % (i+1))
    ax4.legend()

    ax5 = axes[0,2]
    ax6 = axes[1,2]

    # Guinier Plot
    sg_list = make_guinier_plot(ax5, qv, decomposition.get_xr_components(), title="XR Guinier Plot",
                                rg_rank1=rank1_rgs_for_legend(decomposition))

    # Kratky Plot
    make_kratky_plot(ax6, qv, P, sg_list, title="XR Kratky Plot")

    fig.tight_layout()
    fig.subplots_adjust(wspace=1.5)

    if debug:
        plt.show()

    from molass.PlotUtils.PlotResult import PlotResult
    return PlotResult(fig, axes, axt=axt)