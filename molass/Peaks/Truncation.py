"""
    Peaks.Truncation.py

    Is a peak cut by the start or the end of the data? (molass-library#436) Nothing else tells the user that **the elution ends inside a peak**: the baseline correction then has no
    tail to anchor, and everything computed on the last frames (the second-direction report, the rank-2 correction) is affected without any warning. Evidence: molass-researcher
    experiment 70 (``experiments/70_guinier_extensibility/README.md``, rounds 5-6; the file ``20180526/OA`` has its last 10 frames still at 65 % of the apex).

    The check reads the **corrected** i-curve (after the baseline correction): the mean of the first / last ``EDGE_FRAMES`` frames over the apex of the first / last major peak
    (the major-peak rule of :mod:`molass.Peaks.PeakShape`). On a curve that is not baseline-corrected a high baseline at the edge reads as truncation too.
"""
import numpy as np

from molass.Peaks.PeakShape import MEDIAN_KERNEL, MAJOR_HEIGHT, MAJOR_PROMINENCE

EDGE_FRAMES = 10            # the frames at each end that are compared with the apex
TRUNCATED_MIN = 0.2         # the fraction of the apex above which the peak counts as cut (provisional)


class PeakTruncation(dict):
    """Whether the first or the last major peak is cut by the data boundary (molass-library#436).

    A plain ``dict``: ``start`` and ``end`` (the mean of the first / last ``EDGE_FRAMES`` frames as a fraction of the apex of the first / last major peak; ``None`` when the curve has no
    positive height), ``truncated_start`` and ``truncated_end`` (the fraction is at least ``TRUNCATED_MIN``, about 20 %), ``edge_frames`` and ``threshold``. ``messages`` are the plain
    sentences of the flags; the ``repr`` is a one-line summary.
    """

    @property
    def messages(self):
        out = []
        if self.get('truncated_end'):
            out.append(f"the elution ends inside the last peak: the last {self['edge_frames']} frames are still at {self['end']:.0%} of its apex; the baseline cannot be anchored "
                       f"after it and the last frames may carry a drift")
        if self.get('truncated_start'):
            out.append(f"the data start inside the first peak: the first {self['edge_frames']} frames are already at {self['start']:.0%} of its apex; the baseline cannot be anchored "
                       f"before it")
        return out

    def __repr__(self):
        def f(key):
            return "-" if self.get(key) is None else f"{self[key]:.0%}"
        flags = [name for name in ('truncated_start', 'truncated_end') if self.get(name)]
        return f"peak truncation: first {self['edge_frames']} frames at {f('start')} of the first apex, last {self['edge_frames']} at {f('end')} of the last apex" + (
            f" -> {', '.join(flags)}" if flags else " -> not truncated")


def peak_truncation_impl(curve):
    """Compute the :class:`PeakTruncation` of a curve (see ``Curve.peak_truncation()``)."""
    from scipy.signal import medfilt, savgol_filter, find_peaks

    y = np.asarray(curve.y, dtype=float)
    out = PeakTruncation(start=None, end=None, truncated_start=False, truncated_end=False, edge_frames=EDGE_FRAMES, threshold=TRUNCATED_MIN)
    if len(y) < 3 * EDGE_FRAMES:
        return out
    w = max(5, (len(y) // 40) | 1)
    ys = savgol_filter(medfilt(y, MEDIAN_KERNEL), w, 3)
    ymax = float(np.max(ys))
    if not ymax > 0:
        return out
    peaks, _ = find_peaks(ys, height=MAJOR_HEIGHT * ymax, prominence=MAJOR_PROMINENCE * ymax)
    if len(peaks) == 0:
        peaks = np.array([int(np.argmax(ys))])        # a curve that only rises or only falls: the apex is at the edge
    first, last = float(ys[peaks[0]]), float(ys[peaks[-1]])
    out['start'] = float(np.mean(y[:EDGE_FRAMES])) / first if first > 0 else None
    out['end'] = float(np.mean(y[-EDGE_FRAMES:])) / last if last > 0 else None
    out['truncated_start'] = bool(out['start'] is not None and out['start'] >= TRUNCATED_MIN)
    out['truncated_end'] = bool(out['end'] is not None and out['end'] >= TRUNCATED_MIN)
    return out
