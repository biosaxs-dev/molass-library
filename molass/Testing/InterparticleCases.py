"""
    Testing.InterparticleCases.py

    Several components with a chosen c^2 strength each, and the controls that decide whether an indicator of the interparticle effect is specific: a **baseline offset**, an **Rg drift**,
    a **time-growing aggregate** and a **monomer-dimer overlap** (molass-library#443). They were written three times in molass-researcher (experiments 65, 70 and 71) with slightly
    different amplitudes; this is the one definition for the library tests, the experiments and the paper figures. It is built on :func:`hard_sphere_B` and
    :func:`sphere_form_factor` of :mod:`molass.Testing.Interparticle`.

    Typical use::

        qv = np.linspace(0.01, 0.3, 300)
        case = interparticle_cases(qv, error=0.002, rg=[33.0, 22.0], strengths=[0.255, 0.0], case='baseline', amount=0.06)
        case.M, case.E                  # the data and the stated error
        case.curves                     # the true concentration curves (peak 1), one row per component
        case.A, case.B                  # the true profiles (n_q, n_components)
        case.interacting                # [True, False]: which components have a c^2 term
"""
from dataclasses import dataclass, field

import numpy as np

from molass.Testing.Interparticle import hard_sphere_B, sphere_form_factor

CASES = ('clean', 'baseline', 'drift', 'aggregate', 'overlap')
DEFAULT_AMOUNT = {'baseline': 0.03,      # a constant offset, as a fraction of the amplitude of the largest component
                  'drift': 0.07,         # the Rg of every component drifts by +-7 % across its peak
                  'aggregate': 0.03,     # the aggregate grows to this fraction of the intensity of the first component at q = 0.02
                  'overlap': 0.1}        # the dimer has this fraction of the amplitude of the first component at q = 0.02
AGGREGATE_RG = 150.0         # Angstrom
DIMER_RG_FACTOR = 1.26       # the dimer's Rg over the monomer's (a sphere with twice the volume)


def _emg(j, centre, sigma=8.0, tau=14.0):
    """An exponentially modified Gaussian elution peak with its height scaled to 1 (``tau = 0``: a Gaussian)."""
    from scipy.special import erfc
    if tau == 0:
        return np.exp(-0.5 * ((j - centre) / sigma) ** 2)
    c = np.exp(-(j - centre) / tau + sigma ** 2 / (2 * tau ** 2)) * erfc((sigma ** 2 - tau * (j - centre)) / (np.sqrt(2) * sigma * tau))
    return c / c.max()


@dataclass
class InterparticleCase:
    """Simulated frames of several components with their truth (molass-library#443).

    Attributes
    ----------
    M, E : numpy.ndarray, shape (n_q, n_frames)
        The data (with noise ``noise_scale * E``) and the stated error.
    qv, jv : numpy.ndarray
    curves : numpy.ndarray, shape (n_components, n_frames)
        The true concentration curves, peak 1 (the convention of ``strengths``).
    A, B : numpy.ndarray, shape (n_q, n_components)
        The true profile of each component and of its c^2 term (``B = 0`` for a component without effect).
    strengths : list of float
        ``K`` of each component (``hard_sphere_B``).
    interacting : list of bool
        ``strengths > 0``.
    rgs : list of float
    case : str
        ``'clean'``, ``'baseline'``, ``'drift'``, ``'aggregate'`` or ``'overlap'``.
    amount : float
        The size of the artefact (see ``interparticle_cases``); 0 for ``'clean'``.
    noise_scale, seed : float, int
    """
    M: np.ndarray
    E: np.ndarray
    qv: np.ndarray
    jv: np.ndarray
    curves: np.ndarray
    A: np.ndarray
    B: np.ndarray
    strengths: list
    interacting: list
    rgs: list
    case: str
    amount: float
    noise_scale: float
    seed: int
    centres: list = field(default_factory=list)

    def to_ssd(self, wv=None, uv_frames=None, slope=None, intercept=None, uv_noise=None, trimmed=False):
        """A ``SecSaxsData`` of these frames, so that ``case.to_ssd().trimmed_copy().corrected_copy().quick_decomposition(n)`` runs
        (molass-library#449); the arguments mean what they mean in :meth:`InterparticleFrames.to_ssd`.

        The UV matrix is ``UV_SCALE * sum_k spectrum_k(wavelength) * curves_k(f)`` with the true concentration curves (peak 1) of the
        components and a protein spectrum whose nucleic-acid contribution grows by 0.1 per component (so that the components differ in UV).
        The controls (baseline, drift, aggregate, overlap) are in the XR frames only. ``ssd.simulation_truth.case`` is this object.
        """
        from types import SimpleNamespace
        from molass.Testing.Interparticle import _simulated_ssd
        return _simulated_ssd(self, self.curves, [0.1 * k for k in range(len(self.curves))], SimpleNamespace(case=self),
                              wv, uv_frames, slope, intercept, uv_noise, trimmed)


def interparticle_cases(qv, error, rg=24.5, strengths=(0.255,), case='clean', amount=None, noise_scale=1.0, seed=0, n_frames=300, centres=None, amplitudes=0.33):
    """Frames of several components with a chosen c^2 strength each, optionally with a control artefact (molass-library#443).

    Use when: you need known-truth controls for the rank-2 diagnostics: several components with a chosen interparticle strength, or a baseline, drift, aggregate or overlap artefact.

    ``M = sum_k [A_k c_k + B_k c_k^2] + artefact + noise``, ``A_k = amplitude_k * sphere_form_factor(q, rg_k)``, ``B_k = hard_sphere_B(q, A_k, K_k, sqrt(5/3) rg_k)``.

    Parameters
    ----------
    qv : array-like, shape (n_q,)
    error : float, array of shape (n_q,) or array of shape (n_q, n_frames)
        The stated error, also the unit of the noise (``noise = noise_scale * error * N(0, 1)``).
    rg : float or sequence of float
        The Rg of each component (one value for all).
    strengths : sequence of float
        ``K`` of each component (0: no interparticle effect); its length is the number of components.
    case : str
        ``'clean'``: only the c^2 terms. The controls, each of which must not be read as an interparticle effect:
        ``'baseline'`` (a constant offset of ``amount`` times the largest amplitude), ``'drift'`` (the Rg of each component drifts by ``+-amount`` across its peak),
        ``'aggregate'`` (a sphere of Rg 150 A grows in time to ``amount`` of the first component at q = 0.02) and ``'overlap'`` (a dimer, Rg 1.26 times the first component's, with
        ``amount`` of its amplitude at q = 0.02, elutes 50 frames earlier and wider).
    amount : float, optional
        The size of the artefact; the defaults are 0.03, 0.07, 0.03 and 0.1 for the four controls (the amplitudes of molass-researcher experiments 70 and 71).
    noise_scale : float, optional
        1 is the stated level (the researcher studies also use 4); 0 gives noise-free frames.
    seed : int, optional
    n_frames : int, optional
    centres : sequence of float, optional
        The elution centres (default ``80 + 80 k``).
    amplitudes : float or sequence of float, optional

    Returns
    -------
    InterparticleCase
    """
    if case not in CASES:
        raise ValueError(f"unknown case {case!r}; use one of {CASES}")
    qv = np.asarray(qv, dtype=float)
    strengths = [float(k) for k in np.atleast_1d(np.asarray(strengths, dtype=float))]
    n = len(strengths)
    rgs = np.broadcast_to(np.atleast_1d(np.asarray(rg, dtype=float)), (n,)).copy() if np.size(rg) in (1, n) else None
    amps = np.broadcast_to(np.atleast_1d(np.asarray(amplitudes, dtype=float)), (n,)).copy() if np.size(amplitudes) in (1, n) else None
    if rgs is None or amps is None:
        raise ValueError(f"rg and amplitudes must be one value or one per component ({n})")
    centres = [80.0 + 80.0 * k for k in range(n)] if centres is None else [float(c) for c in centres]
    if len(centres) != n:
        raise ValueError(f"centres must have one value per component ({n})")
    amount = 0.0 if case == 'clean' else (DEFAULT_AMOUNT[case] if amount is None else float(amount))

    j = np.arange(n_frames, dtype=float)
    curves = np.array([_emg(j, c) for c in centres])
    A, B = np.zeros((len(qv), n)), np.zeros((len(qv), n))
    M = np.zeros((len(qv), n_frames))
    for k in range(n):
        A[:, k] = amps[k] * sphere_form_factor(qv, rgs[k])
        B[:, k] = hard_sphere_B(qv, A[:, k], strengths[k], np.sqrt(5 / 3) * rgs[k])
        if case == 'drift':
            rg_t = rgs[k] * (1 + amount * np.clip(2 * (j - centres[k]) / 100.0, -1, 1))
            profile = np.array([amps[k] * sphere_form_factor(qv, r) for r in rg_t]).T
            M += profile * curves[k][None, :] + B[:, k][:, None] * (curves[k] ** 2)[None, :]
        else:
            M += A[:, k][:, None] * curves[k][None, :] + B[:, k][:, None] * (curves[k] ** 2)[None, :]

    i02 = int(np.argmin(np.abs(qv - 0.02)))
    if case == 'baseline':
        M += amount * float(np.max(amps)) * np.ones_like(M)
    elif case == 'aggregate':
        aggregate = sphere_form_factor(qv, AGGREGATE_RG)
        growth = amount * np.clip((j - (centres[0] - 77.0)) / 200.0, 0, None)
        M += np.outer(A[i02, 0] * aggregate / aggregate[i02], curves[0] * growth)
    elif case == 'overlap':
        dimer = sphere_form_factor(qv, DIMER_RG_FACTOR * rgs[0])
        M += (amount * A[i02, 0] * dimer / dimer[i02])[:, None] * _emg(j, centres[0] - 50.0, sigma=23.0, tau=0)[None, :]

    error = np.asarray(error, dtype=float)
    E = np.broadcast_to(error.reshape(-1, 1) if error.ndim == 1 else error, (len(qv), n_frames)).copy()
    M = M + noise_scale * E * np.random.default_rng(seed).standard_normal(E.shape)
    return InterparticleCase(M=M, E=E, qv=qv, jv=np.arange(n_frames), curves=curves, A=A, B=B, strengths=strengths, interacting=[k > 0 for k in strengths],
                             rgs=[float(r) for r in rgs], case=case, amount=float(amount), noise_scale=float(noise_scale), seed=int(seed), centres=centres)
