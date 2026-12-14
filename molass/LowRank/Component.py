"""
    LowRank.Component.py

    This module contains the class Component, which is used to store information
    about each component of a LowRankInfo.
"""
import numpy as np
from scipy.interpolate import UnivariateSpline
from scipy.optimize import minimize
import scipy.integrate as integrate
from molass.Global.DidYouMean import DidYouMeanMixin

SAFE_AVOID_WIDTH = 5
LOW_VALUE_RATIO = 0.01

class Component(DidYouMeanMixin):
    """
    A class to represent a component.
    It contains the i-curve, j-curve, concentration curve, and related information.

    Attributes
    ----------
    icurve_array : array-like, shape (N, 2)
        The i-curve array, where the first column is x and the second column is y
    jcurve_array : array-like, shape (M, 3)
        The j-curve array, where the first column is x, the second column is y
        and the third column is error.
    ccurve : array-like, shape (N,)
        The concentration curve.
    peak_index : int
        The index of the peak in the i-curve.
    icurve : Curve or None
        The i-curve object. It is None until it is computed.
    jcurve : Curve or None
        The j-curve object. It is None until it is computed.
    area : float or None
        The area under the i-curve. It is None until it is computed.
    ccurve : array-like, shape (N,) 
        The concentration curve.

    """
    def __init__(self, icurve_array, jcurve_array, ccurve):
        """
        Parameters
        ----------
        icurve_array : array-like, shape (N, 2)
            The i-curve array, where the first column is x and the second column is y.
        jcurve_array : array-like, shape (M, 3)
            The j-curve array, where the first column is x, the second column is y, and the third column is error.
        ccurve : array-like, shape (N,) 
            The concentration curve. 
        """
        self.icurve_array = icurve_array
        self.jcurve_array = jcurve_array
        x, y = self.icurve_array
        self.peak_index = int(np.argmax(y))     # to avoid np.int64()
        self._icurve = None
        self._jcurve = None
        self.area = None
        self.ccurve = ccurve

    @property
    def icurve(self):
        """The i-curve object (same as :meth:`get_icurve`; built on first access)."""
        return self.get_icurve()

    @property
    def jcurve(self):
        """The j-curve object (same as :meth:`get_jcurve`; built on first access)."""
        return self.get_jcurve()

    def get_icurve(self):
        """
        Returns the i-curve object instead of the array.

        Returns
        -------
        The i-curve object which is of type Curve.
        """
        if self._icurve is None:
            from molass.DataObjects.Curve import Curve
            self._icurve = Curve(*self.icurve_array[0:2], type='i')
        return self._icurve

    def get_xy(self):
        """
        Returns ``(x, y)`` of the i-curve (elution), the same as ``get_icurve().get_xy()``.

        Returns
        -------
        x, y : tuple of ndarray
        """
        return self.get_icurve().get_xy()

    def get_jcurve(self):
        """
        Returns the j-curve object instead of the array.

        Returns
        -------
        The j-curve object which is of type Curve.
        """
        if self._jcurve is None:
            from molass.DataObjects.Curve import Curve
            self._jcurve = Curve(*self.jcurve_array[:,0:2].T, type='j')
        return self._jcurve

    def get_jcurve_array(self):
        """
        Returns the j-curve array which contains qv, I and error in case of XR.

        Currently, error is zeros in case of UV.

        This type of array is used as portable data storage for SAXS tools.

        Returns
        -------
        The j-curve array which is of type numpy array of shape (M, 3).
        """
        return self.jcurve_array

    def skewness(self):
        """
        Returns the skewness (third standardized moment) of the component's elution curve.

        Negative means a fronting peak, positive a tailing one, about zero a symmetric one
        (see :meth:`molass.LowRank.ComponentCurve.ComponentCurve.skewness`). The sampled i-curve is
        used when the component has no model curve.

        Returns
        -------
        float
            The skewness, ``nan`` if the curve has no positive area or no spread.
        """
        curve = getattr(self.ccurve, 'skewness', None)
        if callable(curve):
            return curve()
        from molass.Stats.Moment import compute_skewness
        x, y = self.icurve_array[0:2]
        return compute_skewness(x, y)

    def compute_area(self):
        """
        Compute the area under the i-curve.

        Returns
        -------
        float
            The area under the i-curve.
        """
        if self.area is None:
            icurve = self.get_icurve()
            spline = icurve.get_spline()
            x = icurve.x
            self.area = integrate.quad(spline, x[0], x[-1])[0]            
        return self.area

    @staticmethod
    def _inverse_spline(y_, x_, peak_x):
        """The function x(y) of one flank of a peak. A very narrow component leaves only a few points above the low-value
        ratio on a flank (SAMPLE4, three components: 3 points) and a cubic spline needs at least 4 (#453): such a flank is
        interpolated linearly, which does not extrapolate beyond the points (a lower-order spline did, to far outside the
        peak). Fewer than 2 points is reported with the peak position."""
        n = len(y_)
        if n < 2:
            raise ValueError(f"the component with its peak at {peak_x:g} is too narrow to compute its range: "
                             f"{n} point(s) of one flank lie above {LOW_VALUE_RATIO:g} of its height outside "
                             f"{SAFE_AVOID_WIDTH} points of the peak")
        if n < 4:
            y_ = np.asarray(y_, dtype=float)
            x_ = np.asarray(x_, dtype=float)
            return lambda height: np.interp(height, y_, x_)
        return UnivariateSpline(y_, x_, s=0)

    def compute_range(self, area_ratio, debug=False, return_also_fig=False):
        """ Compute the range of the i-curve that contains the given area ratio.
        The range is determined by finding the height that gives the desired area ratio
        and then finding the corresponding x values on the ascending and descending
        parts of the curve.

        Parameters
        ----------
        area_ratio : float
            The area ratio to compute the range for. It should be between 0 and 1.
        debug : bool, optional
            If True, print debug information and show a plot of the i-curve with the
            computed range. Default is False.
        return_also_fig : bool, optional
            If True, return the matplotlib figure object along with the range.
            Default is False.

        Returns
        -------
        tuple
            A tuple containing the start and stop indices of the range.
        """
        icurve = self.get_icurve()
        x, y = icurve.get_xy()
        entire_area = self.compute_area()
        entire_spline = icurve.get_spline()
        target_area = entire_area*area_ratio
        m = self.peak_index
        if debug:
            print("m=", m, "area_ratio=", area_ratio, "target_area=", target_area)

        # search for the suffciently large ends to avoid the strictly increasing issue
        # of UnivariateSpline when s=0
        low_y = y[m]*LOW_VALUE_RATIO
        where_low = np.where(y > low_y)[0]

        asc_start = where_low[0]
        asc_stop = m - SAFE_AVOID_WIDTH + 1
        asc_spline = self._inverse_spline(y[asc_start:asc_stop], x[asc_start:asc_stop], x[m])
        dsc_start = m + SAFE_AVOID_WIDTH
        dsc_stop = where_low[-1]
        y_ = np.flip(y[dsc_start:dsc_stop])
        x_ = np.flip(x[dsc_start:dsc_stop])
        dsc_spline = self._inverse_spline(y_, x_, x[m])
        x0 = int(x[0])

        def ratio_fit_func(p, return_range=False, debug=False):
            height = p[0]
            asc_x = asc_spline(height)
            dsc_x = dsc_spline(height)

            if return_range:
                start = int(asc_x+0.5) - x0
                stop = int(dsc_x+0.5) - x0 + 1
                return start, stop, asc_x, dsc_x
            
            range_area = integrate.quad(entire_spline, asc_x, dsc_x)[0]     # using integrate not np.sum(...) to avoid the smoothness issue
            ret_val = (range_area - target_area)**2
            if debug:
                print("height=", height, "range_area=", range_area, "ret_val=", ret_val)
            return ret_val

        init_height = y[m]/2
        res = minimize(ratio_fit_func, (init_height, ), method='Nelder-Mead')
        start, stop, asc_x, dsc_x = ratio_fit_func(res.x, return_range=True, debug=debug)

        if debug:
            import matplotlib.pyplot as plt
            fig, axes = plt.subplots(ncols=2, figsize=(10,4))
            fig.suptitle("%g-area ratio Range of the Component with Peak at %g" % (area_ratio, x[m]))
            for ax in axes:
                ax.plot(x, y, color='gray', alpha=0.5)
                ax.plot(asc_spline(y[:m]), y[:m])
                ax.plot(dsc_spline(y[m:]), y[m:])
                ax.axhline(res.x[0])
                if False:
                    for i in start, stop-1:
                        ax.axvline(x[i], color="yellow", alpha=0.5)
            
                ax.fill_between(x, y, color='gray', alpha=0.3, label='entire peak area')
                ax.fill_between(x, y, where=(x > asc_x) & (x < dsc_x), color='cyan', alpha=0.3, label='selected area')

                for px in asc_x, dsc_x:
                    ax.axvline(px, color="green", alpha=0.5)
                
                ax.legend()
            axes[1].set_xlim(asc_x - 5, dsc_x + 5)
            if return_also_fig:
                return start, stop, fig

        return start, stop
    
    def make_paired_range(self, range_, minor=False, elm_recs=None, debug=False):
        """
        Create a paired range from the given range.
        Parameters
        ----------
        range_ : tuple of (int, int)
            The range to create the paired range from.
        minor : bool, optional
            If True, create a minor paired range (i.e., only one range).
            If False, create a major paired range (i.e., two ranges). Default is False.
        elm_recs : list or None, optional
            The elution records associated with the ranges. Default is None.
        debug : bool, optional
            If True, print debug information. Default is False.

        Returns
        -------
        PairedRange
            The created PairedRange object.
        """
        if debug:
            from importlib import reload
            import molass.LowRank.PairedRange
            reload(molass.LowRank.PairedRange)
        from molass.LowRank.PairedRange import PairedRange
        return PairedRange(range_, minor=minor, peak_index=self.peak_index, elm_recs=elm_recs)
class XrComponent(Component):
    """
    A class to represent an X-ray (SAXS) component.

    Holds the i-curve (elution), j-curve (scattering profile), concentration curve,
    and related per-component data — i.e. **everything needed for Rg computation**.

    To obtain ``XrComponent`` instances for a decomposition, call
    :meth:`Decomposition.get_xr_components`. Note that
    :attr:`Decomposition.xr_components` (without ``get_``) is a different object —
    it is an alias for ``xr_ccurves`` (elution-only ``ComponentCurve`` parameters)
    and cannot compute Rg.

    For the underlying numpy matrices ``(M, C, P, Pe)``, see
    :meth:`Decomposition.get_xr_matrices`.

    Attributes
    ----------
    sg : SimpleGuinier or None
        The SimpleGuinier object for Rg computation. It is None until it is computed.

    """
    def __init__(self, *args):
        super().__init__(*args)
        self.sg = None
    
    def get_guinier_object(self):
        """
        Get the SimpleGuinier object for Rg computation.

        Returns
        -------
        SimpleGuinier
            The SimpleGuinier object.
        """
        if self.sg is None:
            # from molass_legacy.GuinierAnalyzer.SimpleGuinier import SimpleGuinier
            from molass.Guinier.RgEstimator import RgEstimator
            self.sg = RgEstimator(self.get_jcurve_array())
        return self.sg

    def compute_rg(self, return_object=False):
        """
        Compute the Rg of the component.
        
        Parameters
        ----------
        return_object : bool, optional
            If True, return the Guinier object instead of Rg value.
        """
        sg = self.get_guinier_object()
        if return_object:
            return sg
        else:
            return sg.Rg

    def get_volume_mass(self, q_max=None, qmax_rg=None):
        """
        The concentration-free mass of the component from its volume of correlation (molass-library#381).

        Uses the Guinier Rg and I(0) of the component profile and integrates q*I(q) up to q = 0.3
        (Rambo and Tainer; the same as ATSAS DATVC); no concentration and no Dmax are needed. A protein calibration
        that comes out low: 0.77-0.95 of the sequence mass on 11 SASBDB proteins (median 0.83), not for other particles.
        See :mod:`molass.SAXS.VolumeMass`.

        Parameters
        ----------
        q_max : float, optional
            Upper limit of the integral (1/A). Default 0.3.
        qmax_rg : float, optional
            If given, the limit is ``min(q_max, qmax_rg / Rg)`` (Grant 2022 uses 8 / Rg).

        Returns
        -------
        molass.SAXS.VolumeMass.VolumeMass
            With ``mass`` (kDa), ``vc`` (A^2), ``qr``, the q cut used and ``reason`` if it is NaN.
        """
        from molass.SAXS.VolumeMass import volume_of_correlation, DEFAULT_Q_MAX
        sg = self.get_guinier_object()
        a = self.get_jcurve_array()
        vm = volume_of_correlation(a[:, 0], a[:, 1], sg.Rg, sg.Iz,
                                   q_max=DEFAULT_Q_MAX if q_max is None else q_max, qmax_rg=qmax_rg)
        if not np.isfinite(vm.mass):
            import warnings
            warnings.warn(
                f"The volume mass of this component is nan ({getattr(vm, 'reason', 'no reason given')}); its Guinier Rg is "
                f"{float(sg.Rg):.1f} A. The component may be collapsed or too weak: see decomposition.fit_quality() and "
                "decomposition.bound_report() (molass-library#465).", UserWarning, stacklevel=2)
        return vm
        
    def plot_guinier(self, axes=None, debug=False):
        """
        Plot the Guinier plot of the component.

        Parameters
        ----------
        ax : matplotlib.axes.Axes or None, optional
            The axes to plot on. If None, a new figure and axes are created.
        debug : bool, optional
            If True, print debug information. Default is False.

        Returns
        -------
        matplotlib.axes.Axes
            The axes with the Guinier plot.
        """
        sg = self.get_guinier_object()
        if debug:
            from importlib import reload
            import molass.PlotUtils.GuinierPlot
            reload(molass.PlotUtils.GuinierPlot)
        from molass.PlotUtils.GuinierPlot import guinier_plot_impl
        return guinier_plot_impl(sg, axes=axes, debug=debug)
    
    def inspect_guinier(self, debug=False):
        """
        Inspect the Guinier plot of the component in a new figure.

        Parameters
        ----------
        debug : bool, optional
            If True, print debug information. Default is False.

        Returns
        -------
        matplotlib.figure.Figure
            The figure with the Guinier plot.
        matplotlib.axes.Axes
            The axes with the Guinier plot.
        """
        sg = self.get_guinier_object()
        if debug:
            from importlib import reload
            import molass.PlotUtils.GuinierPlot
            reload(molass.PlotUtils.GuinierPlot)
        from molass.PlotUtils.GuinierPlot import inspect_guinier_plot
        return inspect_guinier_plot(sg, debug=debug)
class UvComponent(Component):
    """
    A class to represent a UV component.
    """
    def __init__(self, *args):
        super().__init__(*args)