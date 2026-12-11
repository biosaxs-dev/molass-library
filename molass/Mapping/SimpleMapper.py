"""
    Mapping.SimpleMapperpy
"""
import numpy as np
from scipy.stats import linregress
from sklearn.linear_model import LinearRegression
from molass.Mapping.MappingInfo import MappingInfo

ACCEPTABLE_COVERAGE_RATIO = 0.50    # < 0.57 for 20201005_1
RELIABLE_COVERAGE_RATIO = 0.60      # < 0.70 for 20201006_1, < 0.80 for 20200125_1, < 0.80 for 20200125_2
ACCEPTABLE_2SIGMA_RATIO = 0.05      #
WIDTH_DISAGREEMENT_RATIO = 1.5      # one-peak mapping: the EGH-moment slope and the half-height width ratio may differ by this factor (#455)
MIN_CORRELATION_GAIN = 0.02         # the width-based mapping must raise the shape correlation by this much to count as better
APPLY_WIDTH_CHECK = False           # True: use the width-based mapping when it is better; False: only record it and warn (experiment 75)

def compute_mapping_coverage(x, y, slope, intercept, debug=False):
    """
    Compute the coverage ratio of the mapping from x to y.
    The coverage ratio is defined as the ratio of the overlapping range
    of the mapped x values and the y values to the total range of x values.
    
    Parameters
    ----------
    x : array-like
        The x values.
    y : array-like
        The y values.
    slope : float
        The slope of the mapping line.
    intercept : float
        The intercept of the mapping line.
    debug : bool, optional
        If True, print debug information.

    Returns
    -------
    coverage_ratio : float
        The coverage ratio of the mapping.
    """
    y_ = x[[0,-1]]*slope + intercept
    ymin = max(y[0], y_[0])
    ymax = min(y[-1], y_[1])
    x_ = (ymin - intercept) / slope, (ymax - intercept) / slope
    xmin = max(x[0], x_[0])
    xmax = min(x[-1], x_[1])
    coverage_ratio = (xmax - xmin) / (x[-1] - x[0]) 
    return coverage_ratio

def estimate_slope_reliability(xr_curve, x, uv_curve, y, coverage_ratio, debug=False):
    """
    Estimate the reliability of the slope based on coverage ratio and peak ratio.
    This is particularly important when there is only one peak in the curves.

    Parameters
    ----------
    xr_curve : Curve
        The X-ray curve.
    x : array-like
        The x values of the peak (mean - std, mean, mean + std).
    uv_curve : Curve
        The UV curve.
    y : array-like
        The y values of the peak (mean - std, mean, mean + std).
    coverage_ratio : float
        The coverage ratio of the mapping.
    debug : bool, optional
        If True, print debug information.

    Returns
    -------
    reliable : bool
        True if the slope is considered reliable, False otherwise.
    """
    if coverage_ratio >= RELIABLE_COVERAGE_RATIO:
        # as in 20201006_1, 20200125_1, 20200125_2
        return True
    else:
        # as in 20201006_1
        pass
    
    rx_peak_ratio = (x[2] - x[0]) / (xr_curve.x[-1] - xr_curve.x[0])
    uv_peak_ratio = (y[2] - y[0]) / (uv_curve.x[-1] - uv_curve.x[0])
    peak_ratio = min(rx_peak_ratio, uv_peak_ratio)
    if debug:
        print(f"estimate_slope_reliability: peak_ratio={peak_ratio}")
    return peak_ratio >= ACCEPTABLE_2SIGMA_RATIO

def compute_mapping_by_full_coverage(xr_curve, xr_peaks, uv_curve, uv_peaks, debug=False):
    """
    Compute the mapping by using the full coverage of the curves.
    This is used when there is only one peak in the curves.
    The mapping is computed by linear regression using three points:
        (mean - std, mean, mean + std)
    The peak point is given more weight than the edges.
    The peak point is determined by the first peak in the curves:

    Parameters
    ----------
    xr_curve : Curve
        The X-ray curve.
    xr_peaks : list of int
        The peak positions in the X-ray curve.
    uv_curve : Curve
        The UV curve.
    uv_peaks : list of int
        The peak positions in the UV curve.
    debug : bool, optional
        If True, print debug information.

    Returns
    -------
    mapping : MappingInfo
        The computed mapping information.
    """
    px = xr_curve.x[xr_peaks[0]]
    py = uv_curve.x[uv_peaks[0]]
    """
    py = px * slope + intercept
    Y = X * slope + intercept
        where  (X,Y) == (xr_curve.x[0], uv_curve.x[0])
            or (X,Y) == (xr_curve.x[-1], uv_curve.x[-1])
    """
    X = np.array([xr_curve.x[0], px, xr_curve.x[-1]]).reshape(3, 1)
    y = np.array([uv_curve.x[0], py, uv_curve.x[-1]])

    reg = LinearRegression().fit(X, y,
                                 sample_weight=[0.1, 0.8, 0.1],   # peak top is more important than the edges
                                 )
    slope = reg.coef_[0]
    intercept = reg.intercept_

    if debug:
        print("X=", X.flatten())
        print("y=", y)
        print("compute_mapping_by_full_coverage: slope=", slope, "intercept=", intercept)
    return MappingInfo(slope, intercept, xr_peaks, uv_peaks, None, None, xr_curve, uv_curve)

def half_height_span(curve, apex_index):
    """The frames ``(left, right)`` where the curve falls to half of its apex height above the median baseline,
    or ``None`` when a crossing is missing (the peak runs into the edge of the curve)."""
    x = np.asarray(curve.x, dtype=float)
    y = np.asarray(curve.y, dtype=float)
    i = int(apex_index)
    base = np.median(y)
    half = base + (y[i] - base) / 2
    if y[i] <= base:
        return None
    left = i
    while left > 0 and y[left] > half:
        left -= 1
    right = i
    while right < len(y) - 1 and y[right] > half:
        right += 1
    if y[left] > half or y[right] > half:
        return None
    xl = x[left] + (half - y[left]) / (y[left + 1] - y[left]) * (x[left + 1] - x[left])
    xr = x[right - 1] + (y[right - 1] - half) / (y[right - 1] - y[right]) * (x[right] - x[right - 1])
    return float(xl), float(xr)


def one_peak_width_check(xr_curve, xr_peak, uv_curve, uv_peak, slope, ratio=None):
    """Compare the slope of a one-peak mapping with the ratio of the half-height widths of the two peaks (#455).

    The EGH-moment slope rests on one fitted width per curve; a fit that follows the baseline (XR sigma 41 against a
    UV sigma of 20 for two peaks of the same half-height width 42 frames, 20200630_1) gives a slope that is off by a
    factor of two without any other check noticing. Returns ``None`` when a half-height width cannot be measured,
    else a dict with ``xr_span``, ``uv_span``, ``width_slope`` (UV width / XR width), ``egh_slope``, ``disagreement``
    (>= 1), ``disagrees`` (``disagreement > ratio``) and, as the alternative mapping through (left, apex, right) of
    both peaks, ``slope`` and ``intercept``."""
    ratio = WIDTH_DISAGREEMENT_RATIO if ratio is None else ratio
    xs = half_height_span(xr_curve, xr_peak)
    ys = half_height_span(uv_curve, uv_peak)
    if xs is None or ys is None or xs[1] <= xs[0] or ys[1] <= ys[0]:
        return None
    width_slope = (ys[1] - ys[0]) / (xs[1] - xs[0])
    disagreement = max(width_slope / slope, slope / width_slope)
    px, py = float(xr_curve.x[xr_peak]), float(uv_curve.x[uv_peak])
    s, b = linregress([xs[0], px, xs[1]], [ys[0], py, ys[1]])[0:2]
    return dict(xr_span=xs, uv_span=ys, width_slope=float(width_slope), egh_slope=float(slope),
                disagreement=float(disagreement), disagrees=bool(disagreement > ratio), slope=float(s), intercept=float(b))


PEAK_CORE_FRACTION = 0.5    # the core of a peak: the contiguous region above this fraction of its height
MIN_CORE_POINTS = 3
VALLEY_SMOOTHING_POINTS = 9     # moving-average width of the curve used to find the valley between neighbouring peaks (#368)
VALLEY_RISE_SIGMAS = 4.0        # a rise of the smoothed curve by this many (smoothed) noise sigmas after its minimum ...
VALLEY_RISE_FLOOR = 0.005       # ... and by at least this fraction of the peak height (clean curves) starts the next peak
MAX_SHIFT_SIGMAS = 1.5          # a core centroid farther than this many peak sigmas from the apex is suspect (#368)

def _core_limit(y, ys, i, direction, level, tol):
    """The index where the core of the peak at i ends on one side: the region above ``level`` (on ``y``),
    cut at the valley towards a neighbouring peak when ``ys`` (the smoothed curve) is not None, i.e. at the
    lowest point of ``ys`` before it rises by more than ``tol`` (#368)."""
    j = i
    jmin, ymin = i, None if ys is None else ys[i]
    while 0 <= j + direction < len(y) and y[j + direction] >= level:
        j += direction
        if ys is None:
            continue
        if ys[j] < ymin:
            jmin, ymin = j, ys[j]
        elif ys[j] > ymin + tol:
            return jmin
    return j

def peak_position_with_sd(x, y, i, fraction=PEAK_CORE_FRACTION, max_shift=None):
    """
    The refined position of the peak at index i and its noise-propagated standard deviation.

    See :func:`refine_peak_position`. The standard deviation propagates the noise of ``y``
    (estimated from the second differences, robustly) through the centroid; it ignores the
    dependence of the core limits on the noise. When the position falls back to ``x[i]``
    the standard deviation is half a sample spacing.

    ``max_shift`` (in the units of x) guards against a core that runs into a neighbouring peak,
    which drags the centroid toward it (#368): when the centroid is farther than ``max_shift`` from
    the apex, the core is cut at the valley towards the neighbour (the lowest point of the smoothed
    curve before it rises again), and when that centroid is still farther than ``max_shift`` the
    apex ``x[i]`` is returned. ``None`` (default) does not check.
    """
    from scipy.ndimage import uniform_filter1d
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    fallback = (float(x[i]), 0.5 * float(np.median(np.diff(x))) if len(x) > 1 else 0.5)
    level = fraction * y[i]
    if not y[i] > 0:
        return fallback
    d2 = y[:-2] - 2 * y[1:-1] + y[2:]
    sigma = 1.4826 * float(np.median(np.abs(d2 - np.median(d2)))) / np.sqrt(6)

    def centroid(ys, tol):
        lo = _core_limit(y, ys, i, -1, level, tol)
        hi = _core_limit(y, ys, i, +1, level, tol)
        if lo == 0 or hi == len(y) - 1 or hi - lo + 1 < MIN_CORE_POINTS:
            return None
        w = y[lo:hi + 1] - level
        xs = x[lo:hi + 1]
        position = float(np.sum(xs * w) / np.sum(w))
        return position, sigma * float(np.sqrt(np.sum((xs - position)**2))) / float(np.sum(w))

    result = centroid(None, None)
    if result is None:
        return fallback
    if max_shift is not None and abs(result[0] - x[i]) > max_shift:
        ys = uniform_filter1d(y, VALLEY_SMOOTHING_POINTS, mode="nearest")
        tol = max(VALLEY_RISE_SIGMAS * sigma / np.sqrt(VALLEY_SMOOTHING_POINTS), VALLEY_RISE_FLOOR * y[i])
        result = centroid(ys, tol)
        if result is None or abs(result[0] - x[i]) > max_shift:
            return fallback
    return result

def refine_peak_position(x, y, i, fraction=PEAK_CORE_FRACTION, max_shift=None):
    """
    Estimate the position of the peak at index i with sub-frame resolution (molass-library#328).

    The apex index of a noisy curve is only good to about one frame, which limits a mapping
    fitted through apexes accordingly. The centroid of the peak core (the contiguous region
    above ``fraction`` of the peak height, weighted by the excess over that level) is
    several times less noise-sensitive.

    Parameters
    ----------
    x, y : array-like
        The curve.
    i : int
        The index of the (integer) peak position.
    fraction : float, optional
        The core is the region above this fraction of the peak height.
    max_shift : float, optional
        Guard against a core that runs into a larger neighbouring peak (#368), see
        :func:`peak_position_with_sd`. Default ``None`` (no check).

    Returns
    -------
    position : float
        The refined peak position in the units of x. Falls back to ``x[i]`` when the core
        is cut by the edge of the curve or too narrow.
    """
    return peak_position_with_sd(x, y, i, fraction, max_shift)[0]

def estimate_resolution_frames(x, sdx, y, sdy, xr_range, num_samples=200, seed=0):
    """
    Rough uncertainty of a mapping fitted through the peak positions, in XR frames (molass-library#337).

    The positions are perturbed by their standard deviations and the mapping is refitted;
    the result is the rms, over the perturbations, of the equivalent XR-frame shift of the
    mapping at the middle of ``xr_range``.
    """
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    rng = np.random.default_rng(seed)
    slope, intercept = linregress(x, y)[0:2]
    mid = 0.5 * (xr_range[0] + xr_range[1])
    shifts = []
    for _ in range(num_samples):
        s, b = linregress(x + rng.normal(0, sdx), y + rng.normal(0, sdy))[0:2]
        shifts.append(((s - slope) * mid + (b - intercept)) / slope)
    return float(np.sqrt(np.mean(np.square(shifts))))

def _max_shift(curve, peaks, estimate_peak_sigma):
    """The largest plausible distance, in the units of curve.x, between a peak's core centroid and its apex:
    ``MAX_SHIFT_SIGMAS`` times the median peak width (``None``, i.e. no check, when no width can be determined)."""
    try:
        sigma = estimate_peak_sigma(curve, np.asarray(peaks, dtype=int))
    except Exception:
        return None
    if sigma is None:
        return None
    x = np.asarray(curve.x, dtype=float)
    return MAX_SHIFT_SIGMAS * sigma * float(np.median(np.diff(x)))

def estimate_mapping_for_matching_peaks(xr_curve, xr_peaks, uv_curve, uv_peaks, retry=True, debug=False):
    """
    Estimate the mapping between xr_curve and uv_curve using the given peak positions.
    The mapping is computed by linear regression using the peak positions.
    If the coverage ratio is not acceptable, it retries with corrected curves.
    Parameters
    ----------
    xr_curve : Curve
        The X-ray curve.
    xr_peaks : list of int
        The peak positions in the X-ray curve.
    uv_curve : Curve
        The UV curve.
    uv_peaks : list of int
        The peak positions in the UV curve.
    retry : bool, optional
        If True, retries with corrected curves if the coverage ratio is not acceptable.
        Default is True.
    debug : bool, optional
        If True, print debug information.

    Returns
    -------
    mapping : MappingInfo
        The estimated mapping information.
    """
    resolution_frames = None
    if len(xr_peaks) > 1:
        # sub-frame positions: the integer apex limits the mapping to about one frame (#328);
        # a centroid far from its apex (core run into a neighbouring peak) is re-cut at the valley (#368)
        from molass.Mapping.PeakMatcher import estimate_peak_sigma
        xr_shift = _max_shift(xr_curve, xr_peaks, estimate_peak_sigma)
        uv_shift = _max_shift(uv_curve, uv_peaks, estimate_peak_sigma)
        xr_fits = [peak_position_with_sd(xr_curve.x, xr_curve.y, i, max_shift=xr_shift) for i in xr_peaks]
        uv_fits = [peak_position_with_sd(uv_curve.x, uv_curve.y, i, max_shift=uv_shift) for i in uv_peaks]
        x = np.array([p for p, _ in xr_fits])
        y = np.array([p for p, _ in uv_fits])
        xr_moment = None
        uv_moment = None
        resolution_frames = estimate_resolution_frames(x, [s for _, s in xr_fits], y, [s for _, s in uv_fits],
                                                       (xr_curve.x[0], xr_curve.x[-1]))

    elif len(xr_peaks) == 1:
        from molass.Stats.EghMoment import EghMoment
        xr_moment = EghMoment(xr_curve, num_peaks=1)
        M, std = xr_moment.get_meanstd()
        x = [M - std, M, M + std]
        uv_moment = EghMoment(uv_curve, num_peaks=1)
        M, std = uv_moment.get_meanstd()
        y = [M - std, M, M + std]

    slope, intercept = linregress(x, y)[0:2]
    coverage_ratio = compute_mapping_coverage(xr_curve.x, uv_curve.x, slope, intercept)
    if debug:
        print(f"Mapping coverage: {coverage_ratio}")
    if coverage_ratio >= ACCEPTABLE_COVERAGE_RATIO:
        if xr_moment is not None:
            # that is a case where we have only one peak in xr_curve
            assert len(xr_peaks) == 1, "xr_peaks should have only one peak."
            assert len(x) == 3, "x should have three elements."
            assert len(y) == 3, "y should have three elements."
            reliable = estimate_slope_reliability(xr_curve, x, uv_curve, y, coverage_ratio, debug=debug)
            if not reliable:
                return compute_mapping_by_full_coverage(xr_curve, xr_peaks, uv_curve, uv_peaks, debug=debug)

        width_check = None
        if xr_moment is not None:
            width_check = one_peak_width_check(xr_curve, xr_peaks[0], uv_curve, uv_peaks[0], slope)
            if width_check is not None and width_check["disagrees"]:
                q_now = MappingInfo(slope, intercept, xr_peaks, uv_peaks, None, None, xr_curve, uv_curve).quality
                q_alt = MappingInfo(width_check["slope"], width_check["intercept"], xr_peaks, uv_peaks, None, None,
                                    xr_curve, uv_curve).quality
                better = bool(q_alt.correlation > q_now.correlation + MIN_CORRELATION_GAIN)     # nan compares False
                width_check.update(correlation=float(q_now.correlation), alt_correlation=float(q_alt.correlation),
                                   alt_coverage=float(q_alt.coverage), alt_better=better)
                if better:
                    import warnings
                    warnings.warn(
                        f"One-peak mapping: the slope from the EGH moments ({slope:.3g}) disagrees with the ratio of the "
                        f"half-height widths of the XR and UV peaks ({width_check['width_slope']:.3g}), and the mapping "
                        f"through the half-height points of both peaks (slope {width_check['slope']:.3g}) matches the "
                        f"shapes better (correlation {q_alt.correlation:.2f} against {q_now.correlation:.2f}). "
                        + ("It is used." if APPLY_WIDTH_CHECK else "It is not used: see mapping.width_check and "
                           "molass.Mapping.SimpleMapper.APPLY_WIDTH_CHECK.") + " (#455)", UserWarning, stacklevel=2)
                    if APPLY_WIDTH_CHECK:
                        slope, intercept = width_check["slope"], width_check["intercept"]

        mapping = MappingInfo(slope, intercept, xr_peaks, uv_peaks, xr_moment, uv_moment, xr_curve, uv_curve,
                              resolution_frames=resolution_frames)
        mapping.width_check = width_check
        return mapping
    else:
        assert retry, "Mapping coverage is not acceptable after retry."
        xr_curve_ = xr_curve.corrected_copy()
        uv_curve_ = uv_curve.corrected_copy()
        return estimate_mapping_for_matching_peaks(xr_curve_, xr_peaks, uv_curve_, uv_peaks, retry=False, debug=debug)

def estimate_mapping_impl(xr_curve, uv_curve, debug=False):
    """
    Estimate the mapping between xr_curve and uv_curve.
    The mapping is computed by identifying groupable peaks in both curves,
    matching them, and then performing linear regression on the matched peaks.

    Parameters
    ----------
    xr_curve : Curve
        The X-ray curve.
    uv_curve : Curve
        The UV curve.
    debug : bool, optional
        If True, print debug information.
        
    Returns
    -------
    mapping : MappingInfo
        The estimated mapping information.
    """
    from molass.Mapping.Grouping import get_groupable_peaks

    xr_peaks, uv_peaks = get_groupable_peaks(xr_curve, uv_curve, debug=debug)
    if debug:
        print(f"Peaks: xr_peaks={xr_peaks}, uv_peaks={uv_peaks}")

    # Always run the shape-correlation matcher, even when raw peak counts already
    # agree: equal counts can still hide a case where a peak on EACH side has no
    # counterpart in the other channel (e.g. one species with no UV signal plus one
    # spurious/noise UV peak) -- KMeans grouping alone can't recognize that and will
    # force a wrong 1:1 pairing. See EcoCas3, molass-library#270.
    from importlib import reload
    import molass.Mapping.PeakMatcher
    reload(molass.Mapping.PeakMatcher)
    from molass.Mapping.PeakMatcher import select_matching_peaks
    xr_peaks, uv_peaks = select_matching_peaks(xr_curve, xr_peaks, uv_curve, uv_peaks, debug=debug)
    if debug:
        import matplotlib.pyplot as plt
        print("xr_peaks=", xr_peaks)
        print("uv_peaks=", uv_peaks)
        fig, (ax1, ax2) = plt.subplots(ncols=2, figsize=(10,4))
        fig.suptitle("selected matching peaks")
        for ax, curve, peaks in [(ax1, uv_curve, uv_peaks), (ax2, xr_curve, xr_peaks)]:
            ax.plot(curve.x, curve.y)
            ax.plot(curve.x[peaks], curve.y[peaks], 'o')
        plt.show()

    try:
        return estimate_mapping_for_matching_peaks(xr_curve, xr_peaks, uv_curve, uv_peaks, debug=debug)
    except:
        from molass_legacy.KekLib.ExceptionTracebacker import log_exception
        log_exception(None, "Failed to estimate mapping for matching peaks.", n=5)
        if len(xr_peaks) == 1:
            return compute_mapping_by_full_coverage(xr_curve, xr_peaks, uv_curve, uv_peaks, debug=debug)
        else:
            raise ValueError(
                "Failed to estimate mapping for matching peaks. "
            )