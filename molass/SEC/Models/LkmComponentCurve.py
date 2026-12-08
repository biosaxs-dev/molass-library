"""
SEC.Models.LkmComponentCurve.py

LKM (Lumped Kinetic Model) component curve.

Each component stores its own (R, k_MT) while sharing (Pe, t0) across all
components in the same decomposition.

Copyright (c) 2024, SAXS Team, KEK-PF
"""
import numpy as np
from molass.LowRank.ComponentCurve import ComponentCurve


class LkmComponentCurve(ComponentCurve):
    """
    A class to represent an LKM component curve.

    Attributes
    ----------
    x : array-like
        The x values (frame numbers).
    Pe : float
        Péclet number (shared column parameter).
    t0 : float
        Hold-up time on the frame-number axis counted from the first frame.
        It includes any delay between frame 0 and the injection.
    k_MT : float
        Mass-transfer rate for this component.
    R : float
        Retention ratio for this component (R = tR / t0 = 1 + k ≥ 1).
    c_inj : float
        Injection concentration (embedded scale parameter).
    rg : float, optional
        Radius of gyration for this component (used by rigorous optimizer).
    """

    model = 'lkm'
    PARAM_NAMES = ('Pe', 't0', 'k_MT', 'R', 'c_inj')

    def __init__(self, x, Pe, t0, k_MT, R, c_inj, rg=None, t_inj=1.0):
        """
        Initializes the LkmComponentCurve.

        Parameters
        ----------
        x : array-like
            Frame-number axis.
        Pe : float
            Péclet number.
        t0 : float
            Hold-up time on the frame-number axis counted from the first frame;
            it includes any delay between frame 0 and the injection.
        k_MT : float
            Mass-transfer rate.
        R : float
            Retention ratio (R = tR / t0 = 1 + k).
        c_inj : float
            Injection concentration (embedded scale parameter).
        rg : float, optional
            Radius of gyration (stored for downstream Guinier analysis).
        t_inj : float, optional
            Injection time (default 1.0).
        """
        from molass.SEC.Models.LkmLinear import lkm_pdf
        self.x = x
        self.Pe = Pe
        self.t0 = t0
        self.k_MT = k_MT
        self.R = R
        self.c_inj = c_inj
        self.t_inj = t_inj
        self.rg = rg if rg is not None else float('nan')
        self.moment = None
        self.params = np.array([Pe, t0, k_MT, R, c_inj])  # flat params for compatibility

        self._lkm_pdf = lkm_pdf
        self._y = lkm_pdf(x, Pe, t0, k_MT, R, c_inj=c_inj, t_inj=t_inj)

    @property
    def y(self):
        """The y-values of the component curve evaluated at self.x."""
        return self._y

    def get_y(self, x=None):
        """
        Returns the y-values.

        Parameters
        ----------
        x : array-like or None
            If None, returns precomputed y at self.x.

        Returns
        -------
        array-like
        """
        if x is None:
            return self._y
        return self._lkm_pdf(x, self.Pe, self.t0, self.k_MT, self.R,
                             c_inj=self.c_inj, t_inj=self.t_inj)

    def get_scale_param(self):
        """Return the scale parameter for this component curve.
        
        For LKM, the scale is c_inj (injection concentration).
        This overrides ComponentCurve.get_scale_param() which returns params[0].
        
        Returns
        -------
        float
            The injection concentration c_inj (params[4]).
        """
        return self.c_inj

    def get_peak_top_x(self):
        return self.x[np.argmax(self._y)]

    def get_params(self):
        """Return (Pe, t0, k_MT, R, c_inj) as a tuple."""
        return (self.Pe, self.t0, self.k_MT, self.R, self.c_inj)
