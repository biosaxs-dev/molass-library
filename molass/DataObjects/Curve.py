"""
    DataObjects.Curve.py
"""
import numpy as np
from bisect import bisect_right
from molass.Global.DidYouMean import DidYouMeanMixin

class Curve(DidYouMeanMixin):
    """A class representing a 1D curve with x and y data.
    
    Attributes
    ----------
    x : array-like
        The x-values of the curve.
    y : array-like
        The y-values of the curve.
    type : str or None
        The type of the curve, e.g., 'i' for intensity curves.  If None, the type is unspecified.
    max_i : int
        The index of the maximum y-value. Computed on first access.
    max_x : float
        The x-value corresponding to the maximum y-value. Computed on first access.
    max_y : float
        The maximum y-value. Computed on first access (it was None until looked up with ``get_max_y()`` before, #458).
    peaks : list of int or None
        The indices of the peaks in the curve. Computed on demand. If None, it has not been computed yet.
    moment : Moment or None
        The moment of the curve. Computed on demand. If None, it has not been computed yet.
    spline : UnivariateSpline or None
        A spline representation of the curve. Computed on demand. If None, it has not been computed yet.
    diff_spline : UnivariateSpline or None
        The derivative spline representation of the curve. Computed on demand. If None, it has not been computed yet.
        
    """
    def __init__(self, x, y, type=None):
        assert len(x) == len(y)
        self.x = x
        self.y = y
        self._max_i = None
        self._max_x = None
        self._max_y = None
        self.type = type
        self.peaks = None
        self.moment = None
        self.spline = None
        self.diff_spline = None
        self.__rmul__ = self.__mul__

    def __add__(self, rhs):
        assert len(self.x) == len(rhs.x)
        return Curve(self.x, self.y + rhs.y, type=self.type)

    def __sub__(self, rhs):
        assert len(self.x) == len(rhs.x)
        return Curve(self.x, self.y - rhs.y, type=self.type)

    def __mul__(self, rhs):
        if type(rhs) is Curve:
            y_ = self.y * rhs.y
        else:
            y_ = self.y * rhs
        return Curve(self.x, y_, type=self.type)

    def get_xy(self):
        """Return the x and y data as a tuple.

        Returns
        -------
        tuple
            A tuple containing the x and y data.
        """
        return self.x, self.y

    def set_max(self):
        """Set the maximum value and its index."""
        m = np.argmax(self.y)
        self._max_i = m
        self._max_x = self.x[m]
        self._max_y = self.y[m]

    # getattr: subclasses that do not call Curve.__init__ still get the lazy behaviour
    @property
    def max_i(self):
        if getattr(self, '_max_i', None) is None:
            self.set_max()
        return self._max_i

    @max_i.setter
    def max_i(self, value):
        self._max_i = value

    @property
    def max_x(self):
        if getattr(self, '_max_x', None) is None:
            self.set_max()
        return self._max_x

    @max_x.setter
    def max_x(self, value):
        self._max_x = value

    @property
    def max_y(self):
        if getattr(self, '_max_y', None) is None:
            self.set_max()
        return self._max_y

    @max_y.setter
    def max_y(self, value):
        self._max_y = value

    def get_max_i(self):
        """Get the index of the maximum y value."""
        return self.max_i

    def get_max_y(self):
        """Get the maximum y value."""
        return self.max_y

    def get_max_x(self):
        """Get the x value corresponding to the maximum y value."""
        return self.max_x

    def get_max_xy(self):
        """Get the (x, y) pair corresponding to the maximum y value."""
        return self.max_x, self.max_y

    def get_peaks(self, debug=False, **kwargs):
        """
        Get the peak positions.
        
        Parameters
        ----------
        debug : bool, optional
            If True, enable debug mode.
        
        Returns
        -------
        list of int
            The list of peak positions (indices of self.x).
        """
        if self.peaks is None:
            if debug:
                from importlib import reload
                import molass.Peaks.Recognizer
                reload(molass.Peaks.Recognizer)
            from molass.Peaks.Recognizer import get_peak_positions
            if self.type != 'i':
                raise TypeError("get_peaks works only for i-curves")
            self.peaks = get_peak_positions(self, debug=debug, **kwargs)
        return self.peaks

    def get_num_major_peaks(self, **kwargs):
        """
        Get the number of major peaks.
        """
        peaks = self.get_peaks(**kwargs)
        return len(peaks)

    def peak_shape(self):
        """
        A model-free shape summary of the main peak (molass-library#431).

        The ``tau`` of a recommended decomposition can read about 0 for a clearly
        fronting peak when extra components carry the asymmetry; the half-height
        asymmetry of the curve itself does not depend on how many components were
        chosen. The curve is median-filtered (7 frames, so that a one-frame spike
        is not taken as the apex) and smoothed; the main peak is the tallest major
        peak, read inside the window from the valley to the neighbouring major
        peak on each side.

        Also available as ``ssd.xr.peak_shape()`` / ``ssd.uv.peak_shape()``.

        Returns
        -------
        PeakShape
            A ``dict`` (:class:`~molass.Peaks.PeakShape.PeakShape`, one-line ``repr``) with

            - ``apex``, ``height``, ``snr``: the apex x, the smoothed height there, and the
              height over the noise scale of the curve (below about 20 the shape values
              are not reliable);
            - ``window``: the main-peak window ``(x_left, x_right)``;
            - ``As50``, ``As10``: the half-width behind the apex over the half-width in
              front of it at 50 % and 10 % of the height (below 1: fronting);
            - ``width50``, ``width10``: the full widths at those levels;
            - ``skewness``: the moment skewness between the 10 % points (negative: fronting).

        Examples
        --------
        ::

            shape = ssd.xr.get_icurve().peak_shape()
            if shape['As50'] is not None and shape['As50'] < 1:
                print(f"the main peak is front-skewed: As50 = {shape['As50']:.2f}")
        """
        from molass.Peaks.PeakShape import peak_shape_impl
        return peak_shape_impl(self)

    def peak_truncation(self):
        """
        Is the first or the last major peak cut by the start or the end of the data? (molass-library#436)

        Compares the mean of the first and of the last 10 frames with the apex of the first and of the last major peak; a fraction of 20 % or more flags
        ``truncated_start`` / ``truncated_end``. Use it on the **corrected** i-curve (a high uncorrected baseline at the edge reads as truncation too).
        Also available as ``ssd.xr.peak_truncation()``. See :class:`molass.Peaks.Truncation.PeakTruncation`.

        Returns
        -------
        PeakTruncation
            A ``dict`` (``start``, ``end``, ``truncated_start``, ``truncated_end``, ``edge_frames``, ``threshold``; ``messages`` are plain sentences).

        Examples
        --------
        ::

            t = ssd.xr.peak_truncation()
            if t['truncated_end']:
                print(*t.messages)
        """
        from molass.Peaks.Truncation import peak_truncation_impl
        return peak_truncation_impl(self)

    def get_moment(self):
        """Get the moment of the curve.

        See :doc:`the after-analysis cookbook </after_analysis>` for
        examples of retrieving total and component elution moments.

        Returns
        -------
        moment: Moment
            The moment object representing the moment of the curve.
        """
        if self.moment is None:
            from molass.Stats.Moment import Moment
            self.moment = Moment(self.x, self.y)
        return self.moment

    def smooth_copy(self):
        """Return a smoothed copy of the curve.
        This is a placeholder for actual smoothing logic."""
        from molass_legacy.KekLib.SciPyCookbook import smooth
        y = smooth(self.y)
        return Curve(self.x, y, type=self.type)

    def get_spline(self):
        """Get a spline representation of the curve."""
        from scipy.interpolate import UnivariateSpline
        if self.spline is None:
            self.spline = UnivariateSpline(self.x, self.y, s=0, ext=3)
        return self.spline

    def get_diff_spline(self):
        """Get the derivative of the spline representation of the curve."""
        if self.diff_spline is None:
            spline = self.get_spline()
            self.diff_spline = spline.derivative()
        return self.diff_spline

    def corrected_copy(self):
        """
        Return a copy of the curve with corrected x values.
        This is a placeholder for actual correction logic.
        """
        assert self.type == 'i', "corrected_copy works only for i-curves"
        from molass_legacy.DataStructure.LPM import get_corrected
        y = get_corrected(self.y, x=self.x)
        return Curve(self.x, y, type=self.type)

def create_icurve(x, M, vector, pickvalue):
    """Create an i-curve from a 2D matrix M by picking a row based on pickvalue.

    Parameters
    ----------
    x : array-like or None
        The x values for the curve. If None, defaults to np.arange(M.shape[1]).
    M : 2D array-like
        The 2D matrix from which to extract the i-curve.
    vector : array-like
        The vector used to determine which row to pick based on pickvalue. Must be sorted.
    pickvalue : float
        The value used to select the appropriate row from M.

    Returns
    -------
    Curve
        The resulting i-curve.
    """
    if x is None:
        x = np.arange(M.shape[1])
    i = bisect_right(vector, pickvalue)
    y = M[i,:]
    return Curve(x, y, type='i')

def create_jcurve(x, M, j):
    """Create a j-curve from a 2D matrix M by picking a column j.

    Parameters
    ----------
    x : array-like or None
        The x values for the curve. If None, defaults to np.arange(M.shape[0]).
    M : 2D array-like
        The 2D matrix from which to extract the j-curve.
    j : int
        The column index to extract.
        
    Returns
    -------
    Curve
        The resulting j-curve.
    """
    y = M[:,j]
    return Curve(x, y, type='j')