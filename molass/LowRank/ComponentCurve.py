"""
    LowRank.ComponentCurve.py
"""
import numpy as np
from molass.SEC.Models.Simple import egh

class ComponentCurve:
    """
    A class to represent a component curve.

    This object stores the *elution-curve* EGH parameters (H, tR, sigma, tau)
    and can evaluate the model curve, but it does **not** hold scattering
    profiles and therefore cannot compute Rg directly.

    To obtain Rg values, use one of:

    - ``decomp.get_rgs()`` — list of Rg for all components.
    - ``decomp.get_xr_components()`` — returns ``XrComponent`` objects,
      each of which has ``get_guinier_object()`` for full Guinier-fit results.

    Attributes
    ----------
    x : array-like
        The x-values of the component curve.
    params : array-like
        The EGH parameters ``[H, tR, sigma, tau]`` of the component curve.
    moment : Moment or None
        The moment of the component curve. Computed on demand. If None, it has not been computed yet.
    """
    def __init__(self, x, params):
        """ Initializes the ComponentCurve object with the given x-values and parameters.

        Parameters
        ----------
        x : array-like
            The x-values of the component curve.
        params : array-like
            The parameters of the component curve.
        """
        self.x = x
        self.params = np.asarray(params)
        self.moment = None
        self.model = 'egh'  # default model

    @property
    def y(self):
        """The y-values of the component curve evaluated at self.x."""
        return self.get_y(self.x)

    def get_y(self, x=None):
        """
        Returns the y-values of the component curve.

        Parameters
        ----------
        x : array-like or None, optional
            The x-values to compute the y-values for. If None, uses the object's x-values.

        Returns
        -------
        array-like
            The y-values of the component curve.    
        """
        if x is None:
            x = self.x  
        return egh(x, *self.params)

    def get_xy(self):
        """
        Returns the x and y values of the component curve.

        ``y`` is the fitted curve **on its own scale** (its height is the fitted amplitude, not 1); it is the library curve of the decomposition. The rank-2
        (interparticle) correction does not use it as it is: the soft-bounded LRF works with a *refined* curve (peak = 1, an effective curve for the c^2 model, not
        the EGH or UV curve). :meth:`molass.LowRank.Decomposition.Decomposition.get_component_curves` returns either one with a stated scale (molass-library#442).

        Returns
        -------
        tuple of array-like
            The x and y values of the component curve.
        """
        x = self.x
        return x, self.get_y()

    def skewness(self):
        """
        Returns the skewness (third standardized moment) of the sampled elution curve.

        Defined for every elution model, because it is computed from the curve and not from the
        parameters. Negative means a fronting peak (a longer leading side), positive a tailing one,
        about zero a symmetric one. The value does not depend on the height of the curve.

        Returns
        -------
        float
            The skewness, ``nan`` if the curve has no positive area or no spread.
        """
        from molass.Stats.Moment import compute_skewness
        return compute_skewness(*self.get_xy())

    def get_moment(self):
        """
        Returns the moment of the component curve.

        Returns
        -------
        Moment
            The moment of the component curve.
        """
        if self.moment is None:
            from molass.Stats.Moment import Moment
            x, y = self.get_xy()
            self.moment = Moment(x, y)
        return self.moment

    def get_params(self):
        """
        Returns the parameters of the component curve.

        What the positions mean depends on the elution model: see :meth:`param_dict` for the names.

        Returns
        -------
        array-like
            The parameters of the component curve.
        """
        return self.params

    # the names of ``params`` by position; a subclass sets its own (EGH here), SDM chooses per variant in param_names()
    PARAM_NAMES = ('H', 'tR', 'sigma', 'tau')

    def param_names(self):
        """The names of the parameters by position, as a tuple (``('H', 'tR', 'sigma', 'tau')`` for EGH)."""
        return tuple(self.PARAM_NAMES)

    def param_dict(self):
        """The parameters by name, ``{'H': ..., 'tR': ..., 'sigma': ..., 'tau': ...}`` for EGH.

        The meaning of a position depends on the elution model (``params[3]`` is ``tau`` for EGH but ``b``
        for EDM), so read a parameter by name where the model matters. The names are the model's own:
        EDM ``t0, u, a, b, e, Dz, c_inj``; LKM ``Pe, t0, k_MT, R, c_inj``; GRM
        ``Pe, t0, R_p, D_eff, a_star, F_ratio, k_ext, R, c_inj``; SDM the arguments of its PDF.
        For a model-independent measure of asymmetry use :meth:`skewness`.

        Returns
        -------
        dict
            Parameter name -> value, in the order of ``get_params()``.
        """
        names = self.param_names()
        values = np.asarray(self.get_params(), dtype=float).ravel()
        if len(names) != len(values):
            raise ValueError(f"{type(self).__name__} has {len(values)} parameters but {len(names)} names {names}")
        return dict(zip(names, (float(v) for v in values)))

    def _named_param(self, name, meaning):
        names = self.param_names()
        if name not in names:
            raise AttributeError(
                f"a {self.model!r} component curve has no parameter {name!r} ({meaning}); its parameters are {names}. "
                f"Use skewness() for the asymmetry of any model.")
        return self.param_dict()[name]

    @property
    def tau(self):
        """The EGH asymmetry parameter (negative: fronting). Only the EGH model has it: AttributeError otherwise."""
        return self._named_param('tau', 'the EGH asymmetry')

    @property
    def b(self):
        """The EDM isotherm curvature (negative: fronting; large values are normal, the shape depends on ``b * c_inj``).
        Only the EDM model has it: AttributeError otherwise."""
        return self._named_param('b', 'the EDM isotherm curvature')

    def get_peak_top_x(self):
        """
        Returns the x value at the peak top.
        
        Returns
        -------
        float
            The x value at the peak top.
        """
        return self.params[1]   # peak position in EGH model, note that this in valid only for EGH model

    def get_peak_position(self):
        """Alias for get_peak_top_x(). See molass-library#245."""
        return self.get_peak_top_x()

    def get_scale_param(self):
        """Return the area scaling factor.

        Returns
        -------
        float
            The scale parameter.

        .. warning::
            The base implementation returns ``self.params[0]``, which equals
            the scale **only for EGH** (params layout: ``[H, mu, sigma, tau]``).
            Subclasses whose ``params[0]`` is not the scale (e.g. LKM and GRM
            where ``params[0] = Pe``) **must** override this method.
            See molass-library issue #209.
        """
        return self.params[0]   # scale in EGH model — override in non-EGH subclasses!


class TabulatedCurve(ComponentCurve):
    """An elution curve given by its values on frames (``x``, ``y``) (molass-library#489).

    Use when: you give a decomposition a concentration curve of your own (``decomp.with_ccurves``).

    Not an elution model: it has no parameters and cannot be optimized rigorously.
    """
    PARAM_NAMES = ()

    def __init__(self, x, y):
        x, y = np.asarray(x, float), np.asarray(y, float)
        if x.shape != y.shape:
            raise ValueError("x and y must have the same shape")
        super().__init__(x, [])
        self._y = y
        self.model = 'tabulated'

    def get_y(self, x=None):
        """The values on the frames ``x`` (linear interpolation, 0 outside; default: the curve's own frames).

        Use when: you read a tabulated elution curve on other frames.
        """
        if x is None:
            return self._y.copy()
        return np.interp(x, self.x, self._y, left=0.0, right=0.0)

    def get_peak_top_x(self):
        """The frame of the largest value.

        Use when: you need the peak frame of a tabulated elution curve.
        """
        return float(self.x[np.argmax(self._y)])

    def get_scale_param(self):
        """The largest value (the height).

        Use when: you need the scale of a tabulated elution curve.
        """
        return float(self._y.max())