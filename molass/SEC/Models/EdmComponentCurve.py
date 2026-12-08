"""
    SEC.Models.EdmComponentCurve.py

"""
import numpy as np
from molass_legacy.Models.RateTheory.EDM import edm_impl
from molass.LowRank.ComponentCurve import ComponentCurve

class EdmColumn:
    """
    A class to represent an EDM column.

    Attributes
    ----------
    params : tuple
        The EDM column parameters ``(t0, u, a, b, e, Dz, c_inj)``.
    """
    def __init__(self, params):
        """
        Initializes the EDM column.

        Parameters
        ----------
        params : tuple
            The EDM column parameters ``(t0, u, a, b, e, Dz, c_inj)``.
        """
        self.params = params

    def get_params(self):
        """
        Returns the parameters of the EDM column.

        Returns
        -------
        tuple
            The parameters of the EDM column.
        """
        return self.params

class EdmComponentCurve(ComponentCurve):
    """
    A class to represent an EDM component curve.

    Attributes
    ----------
    x : array-like
        The x values.
    params : tuple
        The EDM parameters ``(t0, u, a, b, e, Dz, c_inj)``.
        Here ``t0`` is the injection instant (time shift); use ``tI`` for
        the compatible public name.
    """
    PARAM_NAMES = ('t0', 'u', 'a', 'b', 'e', 'Dz', 'c_inj')

    def __init__(self, x, params, model='edm'):
        """
        Initializes the EDM component curve.
        Parameters
        ----------
        x : array-like
            The x values.
        params : tuple
            The EDM parameters ``(t0, u, a, b, e, Dz, c_inj)``.
        model : str, optional
            Model tag. Always ``'edm'`` -- t0, u, e, Dz are shared across
            components (the constrained/shared-column parameterisation).
        """
        self.x = x
        self.params = params
        self.moment = None
        self.model = model

    @property
    def tI(self):
        """Injection instant; read-only alias for params[0] (t0)."""
        return self.params[0]
    
    def get_y(self, x=None):
        """
        Returns the y values for the given x values.

        Parameters
        ----------
        x : array-like or None, optional
            The x values to get the y values for. If None, uses the object's x values.

        Returns
        -------
        array-like

        """
        if x is None:
            x = self.x
        return edm_impl(x, *self.params)
    
    def get_peak_top_x(self):
        """Return the frame number at the peak maximum."""
        import numpy as np
        return float(self.x[np.argmax(self.get_y())])
    
    def get_scale_param(self):
        """Return the scale parameter for this component curve.
        
        For EDM, the scale is c_inj (injection concentration), which is params[6].
        This overrides ComponentCurve.get_scale_param() which returns params[0].
        
        Returns
        -------
        float
            The injection concentration c_inj (params[6]).
        """
        return self.params[6]  # c_inj (NOT params[0] which is t0)