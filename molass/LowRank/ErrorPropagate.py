"""
    LwRank.ErrorPropagate.py

    This module is used to propagate the error of the low rank approximation.
"""
import numpy as np

def compute_propagated_error(M, P, E):
    """
    Compute the propagated error of the low rank approximation.
    The propagated error Pe is computed using the formula:
        Pe = sqrt( (E^2) * (W^2) )

    Parameters
    ----------
    M : 2D array-like
        The matrix used for the low rank approximation.
    P : 2D array-like
        The projected matrix.
    E : 2D array-like
        The error matrix corresponding to M.
        
    Returns
    -------
    Pe : 2D array-like
        The propagated error matrix corresponding to P.

    Notes
    -----
    This is the linear propagation of ``E`` through the pseudoinverse of ``M``; it is **not** a validated uncertainty of a nonlinear correction (the rank-2
    correction moves ``P`` away from the column space of ``M``). The pseudoinverse drops the singular directions below the numerical-rank tolerance
    ``max(M.shape) * eps`` of the largest one (molass-library#440): ``M`` is a denoised (low-rank) matrix, and a direction of relative size 1e-14 left in it
    made the propagated error 1e8-1e9 times the profile for a corrected profile with a part outside the nominal subspace.
    """
    M_pinv = np.linalg.pinv(M, rcond=max(np.shape(M)) * np.finfo(float).eps)
    W = np.dot(M_pinv, P)
    Pe = np.sqrt(np.dot(E**2, W**2))
    return Pe