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
    **What it is.** The statistical error only: ``E`` propagated linearly, as if ``P = M W`` with ``W = pinv(M) P`` fixed. For the plain fit ``P = M pinv(C)`` of a given curve matrix
    ``C`` this is exact (``W = pinv(C)``, tested). For a rank-2 corrected profile the curve (refined from the data), the strength ``K`` and the weights are themselves estimated
    from the data and the correction is nonlinear in ``M``; the soft-bounded LRF therefore does **not** use this function for its corrected columns: it propagates ``E``
    through its own estimator, including the noise of the fitted c^2 ratio (molass-library#448; ``soft_bounded_info[k]['P_err']``). Neither contains the uncertainty of the
    curve and ``K`` nor the bias of the correction. Measured against the scatter over noise draws (hard-sphere truths K = 0.255 and 0.51, library pipeline): rank 1
    scatter/Pe 1.0-1.6; rank 2 (soft-bounded) 1.0-1.35 over the whole q range, also without an effect and at four times the noise;
    ``rank2_report()`` flags a ``Pe`` that is as large as the profile (``uncertainty_not_informative``).

    This is the linear propagation of ``E`` through the pseudoinverse of ``M``; it is **not** a validated uncertainty of a nonlinear correction (the rank-2
    correction moves ``P`` away from the column space of ``M``). The pseudoinverse drops the singular directions below the numerical-rank tolerance
    ``max(M.shape) * eps`` of the largest one (molass-library#440): ``M`` is a denoised (low-rank) matrix, and a direction of relative size 1e-14 left in it
    made the propagated error 1e8-1e9 times the profile for a corrected profile with a part outside the nominal subspace.
    """
    M_pinv = np.linalg.pinv(M, rcond=max(np.shape(M)) * np.finfo(float).eps)
    W = np.dot(M_pinv, P)
    Pe = np.sqrt(np.dot(E**2, W**2))
    return Pe