"""
    Peaks.PeakShape.py

    A model-free shape summary of the main peak of a curve (molass-library#431): the half-height
    asymmetry and the skewness do not depend on how many components a decomposition chose, while
    the ``tau`` of a recommended decomposition can read about 0 for a clearly fronting peak when
    extra components carry the asymmetry. Reference implementation and behaviour: molass-researcher
    ``experiments/68_fronting_interparticle/68e_focus.py`` (validated on SAMPLE3 and 13 hand-picked
    local data sets).
"""
import numpy as np

MEDIAN_KERNEL = 7           # frames; a spike of a few frames must not become the apex (20170226/Sugiyama has one at frame 288)
MAJOR_HEIGHT = 0.1          # peaks above this fraction of the tallest count as neighbours for the main-peak window ...
MAJOR_PROMINENCE = 0.05     # ... when their prominence is at least this fraction of the tallest


class PeakShape(dict):
    """The model-free shape of the main peak of a curve (molass-library#431).

    A plain ``dict`` with the keys below; the ``repr`` is a one-line summary.

    - ``apex``: the x of the apex of the smoothed curve inside the main-peak window.
    - ``height``: the smoothed height at the apex.
    - ``snr``: ``height`` over the noise scale of the curve (the robust scatter around the
      smoothed curve); below about 20 the shape values are not reliable.
    - ``window``: ``(x_left, x_right)``, from the valley to the neighbouring major peak on each
      side (the data end where there is none); the shape is read inside it.
    - ``As50``, ``As10``: the half-width behind the apex over the half-width in front of it, at
      50 % and 10 % of the height (below 1: fronting, above 1: tailing); ``None`` when the curve
      does not fall below that level inside the window.
    - ``width50``, ``width10``: the full widths at those levels.
    - ``skewness``: the moment skewness of the curve between the 10 % points (negative: fronting).
    """

    def __repr__(self):
        def f(key, nd=2):
            v = self.get(key)
            return "-" if v is None else f"{v:.{nd}f}"
        return (f"main peak shape: apex x={f('apex', 1)}, As50 {f('As50')}, As10 {f('As10')} "
                f"(back/front half-widths; < 1: fronting), skewness {f('skewness')}, snr {f('snr', 0)}")


def _crossing(x, ys, i0, thr, step, lo, hi):
    """The x where ``ys``, walking from index ``i0`` by ``step`` inside ``[lo, hi]``, first falls
    below ``thr`` (linear interpolation), or ``None`` when it does not inside the window."""
    j = i0
    while lo <= j + step <= hi and ys[j] >= thr:
        j += step
    if ys[j] >= thr:
        return None
    k = j - step
    return float(x[j] + (thr - ys[j]) * (x[k] - x[j]) / (ys[k] - ys[j]))


def peak_shape_impl(curve):
    """Compute the :class:`PeakShape` of a curve (see ``Curve.peak_shape()``)."""
    from scipy.signal import medfilt, savgol_filter, find_peaks

    x = np.asarray(curve.x, dtype=float)
    y = np.asarray(curve.y, dtype=float)
    w = max(5, (len(y) // 40) | 1)
    ys = savgol_filter(medfilt(y, MEDIAN_KERNEL), w, 3)
    resid = y - ys
    noise = 1.4826 * float(np.median(np.abs(resid - np.median(resid))))

    ymax_all = float(np.max(ys))
    if ymax_all > 0:
        peaks, _ = find_peaks(ys, height=MAJOR_HEIGHT * ymax_all, prominence=MAJOR_PROMINENCE * ymax_all)
    else:
        peaks = np.array([], dtype=int)
    if len(peaks) == 0:
        peaks = np.array([int(np.argmax(ys))])
    i0 = int(peaks[np.argmax(ys[peaks])])
    left_peaks = peaks[peaks < i0]
    right_peaks = peaks[peaks > i0]
    # the window: from the valley to the neighbouring major peak on each side (the data end where there is none)
    lo = int(left_peaks[-1] + np.argmin(ys[left_peaks[-1]:i0 + 1])) if len(left_peaks) else 0
    hi = int(i0 + np.argmin(ys[i0:right_peaks[0] + 1])) if len(right_peaks) else len(y) - 1

    height = float(ys[i0])
    out = PeakShape(apex=float(x[i0]), height=height,
                    snr=(height / noise if noise > 0 else None),
                    window=(float(x[lo]), float(x[hi])),
                    As50=None, width50=None, As10=None, width10=None, skewness=None)
    if not height > 0:
        return out

    crossings = {}
    for f in (0.5, 0.1):
        xl = _crossing(x, ys, i0, f * height, -1, lo, hi)
        xr = _crossing(x, ys, i0, f * height, +1, lo, hi)
        crossings[f] = (xl, xr)
        level = int(f * 100)
        if xl is not None and xr is not None and x[i0] > xl:
            out[f"As{level}"] = (xr - x[i0]) / (x[i0] - xl)
            out[f"width{level}"] = xr - xl
    xl10, xr10 = crossings[0.1]
    if xl10 is not None and xr10 is not None:
        m = (x >= xl10) & (x <= xr10)
        wgt = np.clip(ys[m], 0, None)
        if m.sum() > 5 and wgt.sum() > 0:
            mu = np.sum(x[m] * wgt) / wgt.sum()
            var = np.sum((x[m] - mu) ** 2 * wgt) / wgt.sum()
            if var > 0:
                out["skewness"] = float(np.sum((x[m] - mu) ** 3 * wgt) / wgt.sum() / var ** 1.5)
    return out
