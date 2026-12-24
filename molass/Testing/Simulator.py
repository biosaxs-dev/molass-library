"""
    Testing.Simulator.py

    A known-truth SEC-SAXS simulator (molass-library#340): species with Gaussian elution,
    sphere-like scattering and UV spectra, and a UV->XR mapping, to verify analyses against
    the truth (mapping resolution, homogeneity, decompositions, ...).

    Model (SAMPLE1 geometry by default): ``I(q, f) = sum_i m_i c_i(f) P_i(q)`` (``P_i`` is the sphere form
    factor unless ``Species.shape`` says otherwise) and
    ``A(lambda, u) = sum_i s c_i(f_u) eps_i(lambda)`` where ``c_i`` is the Gaussian elution of
    species i and the UV frame u sees the XR frame ``f_u = (u - intercept) / slope - uv_late``.
"""
from dataclasses import dataclass
from types import SimpleNamespace

import numpy as np

QV = np.linspace(0.0143, 0.4268, 984)
WV = np.linspace(250.112, 449.959, 254)
XR_FRAMES = np.arange(241)
UV_FRAMES = np.arange(3, 352)
SLOPE, INTERCEPT = 1.4493, 3.464    # the UV->XR mapping of SAMPLE1
SIGMA_XR, SIGMA_UV, UV_SCALE = 0.02, 0.0007, 0.5


def sphere(q, rg):
    """Scattering profile of a homogeneous sphere with the radius of gyration ``rg``."""
    x = q * rg * np.sqrt(5 / 3)
    return (3 * (np.sin(x) - x * np.cos(x)) / x ** 3) ** 2


def protein(w):
    return np.exp(-0.5 * ((w - 278) / np.where(w < 278, 17.0, 12.0)) ** 2)


def nucleic(w):
    return np.exp(-0.5 * ((w - 260) / 20.0) ** 2)


def scatter(w):
    return (w / 320.0) ** -4


SHAPE_NAMES = ("sphere", "ellipsoid", "cylinder", "chain")
DEFAULT_SHAPE_ARG = {"ellipsoid": 3.0, "cylinder": 10.0}
_COARSE_Q_POINTS = 250      # form factors of non-spherical shapes are evaluated on this grid and interpolated


def shape_profile(shape, rg, qv, shape_arg=None):
    """Normalized scattering profile ``P(q)`` (``P(0) = 1``) of a particle with radius of gyration ``rg``.

    Parameters
    ----------
    shape : str or callable
        ``"sphere"``, ``"ellipsoid"`` (prolate of revolution, semi-axes R, R, eps*R; ``shape_arg`` = eps,
        default 3), ``"cylinder"`` (``shape_arg`` = length/radius, default 10), ``"chain"`` (Gaussian
        chain), or a callable ``f(q, rg)`` returning ``P(q)``. The shapes are the exact form factors of
        :mod:`molass.Kratky.FormFactors`, scaled so that their Rg is ``rg``.
    rg : float
    qv : array-like
    shape_arg : float, optional
    """
    qv = np.asarray(qv, dtype=float)
    if callable(shape):
        return np.asarray(shape(qv, rg), dtype=float)
    if shape == "sphere":
        return sphere(qv, rg)
    from molass.Kratky import FormFactors as ff
    if shape == "ellipsoid":
        eps = DEFAULT_SHAPE_ARG["ellipsoid"] if shape_arg is None else shape_arg
        fn = lambda q: ff.ellipsoid_P(q, rg/ff.ellipsoid_Rg(1.0, eps), eps)
    elif shape == "cylinder":
        aspect = DEFAULT_SHAPE_ARG["cylinder"] if shape_arg is None else shape_arg
        R = rg/ff.cylinder_Rg(1.0, aspect)
        fn = lambda q: ff.cylinder_P(q, R, aspect*R)
    elif shape in ("chain", "gaussian_chain"):
        fn = lambda q: ff.gaussian_chain_P(q, rg)
    else:
        raise ValueError(f"unknown shape {shape!r}; use one of {SHAPE_NAMES} or a callable f(q, rg)")
    if len(qv) <= _COARSE_Q_POINTS:
        return fn(qv)
    from scipy.interpolate import CubicSpline
    coarse = np.linspace(qv.min(), qv.max(), _COARSE_Q_POINTS)
    return CubicSpline(coarse, fn(coarse))(qv)


def _solved_shape(rg_of_parameter, parameter_bounds, profile_of_parameter):
    """A ``Species.shape`` callable ``f(q, rg)`` whose single shape parameter is solved for the requested Rg."""
    from scipy.optimize import brentq
    lo, hi = parameter_bounds
    rg_lo, rg_hi = rg_of_parameter(lo), rg_of_parameter(hi)

    def shape(q, rg):
        if not min(rg_lo, rg_hi) - 1e-9 <= rg <= max(rg_lo, rg_hi) + 1e-9:
            raise ValueError(f"rg={rg:.4g} is outside the range {min(rg_lo, rg_hi):.4g}..{max(rg_lo, rg_hi):.4g} "
                             "reachable with this shape")
        p = brentq(lambda x: rg_of_parameter(x) - rg, lo, hi)
        return profile_of_parameter(np.asarray(q, dtype=float), p)
    return shape


def tail_shape(R=27.0, rg_c=18.0, n_chains=1, nonpenetrating=True):
    """``Species.shape`` for a folded sphere (radius ``R``) with ``n_chains`` disordered Gaussian-chain tails
    (radius of gyration ``rg_c`` each; Pedersen 1997, item 25: :func:`molass.Kratky.FormFactors.sphere_chains_P`).

    The share of the scattering mass carried by the tails is solved (between 0 and 0.4, where the Rg still
    rises with the share) so that the species has the requested ``Species.rg``; a ``ValueError`` is raised
    for an Rg outside that range (for the defaults about 20.9 to 32 A).
    """
    from molass.Kratky import FormFactors as ff
    return _solved_shape(lambda phi: float(ff.sphere_chains_Rg(R, rg_c, phi, n_chains, nonpenetrating)), (0.0, 0.4),
                         lambda q, phi: ff.sphere_chains_P(q, R, rg_c, phi, n_chains, nonpenetrating))


def fold_unfold_shape(rg_fold=20.0, rg_unfold=55.0):
    """``Species.shape`` for a fast-exchange mix of a folded sphere (radius of gyration ``rg_fold``) and an
    unfolded Gaussian chain (``rg_unfold``) of equal mass (:func:`molass.Kratky.FormFactors.fold_unfold_P`).
    The unfolded fraction is solved so that the species has the requested ``Species.rg``
    (between ``rg_fold`` and ``rg_unfold``)."""
    from molass.Kratky import FormFactors as ff
    return _solved_shape(lambda f: float(ff.fold_unfold_Rg(rg_fold, rg_unfold, f)), (0.0, 1.0),
                         lambda q, f: ff.fold_unfold_P(q, rg_fold, rg_unfold, f))


@dataclass
class Interaction:
    """An interparticle interaction for :func:`simulate_ssd` (molass-library#489).

    Use when: the simulated species need a concentration-dependent structure factor on top of their profiles.

    ``I_i(q, f) = m_i c_i(f) P_i(q) S(q, x_i(f))`` with ``x_i = c_tot(f) / max c_tot`` for ``through='total'`` (every species feels the total
    concentration, the sum of the elution curves) or ``c_i(f) / max c_tot`` for ``through='own'`` (only its own). ``kind='hard_sphere'`` is the
    decoupling form ``S = 1 - K x Phi(2 q R_eff)`` (:func:`molass.Testing.hard_sphere_B`); ``kind='percus_yevick'`` uses the Percus-Yevick
    structure factor of hard spheres of radius ``R_eff`` with volume fraction ``eta_peak() * x``.

    Parameters
    ----------
    K : float
        The strength at the peak total concentration (``S(0) = 1 - K``). Also sets the volume fraction of ``'percus_yevick'``.
    R_eff : float
        The effective radius (A); a compact protein of radius of gyration ``rg`` has ``sqrt(5/3) rg``.
    kind : str, optional
        ``'hard_sphere'`` (default) or ``'percus_yevick'``.
    through : str, optional
        ``'total'`` (default) or ``'own'``.
    """
    K: float
    R_eff: float
    kind: str = "hard_sphere"
    through: str = "total"
    Q_CAL = 0.02

    def __post_init__(self):
        if self.kind not in ("hard_sphere", "percus_yevick"):
            raise ValueError(f"unknown kind {self.kind!r}; use 'hard_sphere' or 'percus_yevick'")
        if self.through not in ("total", "own"):
            raise ValueError(f"unknown through {self.through!r}; use 'total' or 'own'")

    def eta_peak(self):
        """The Percus-Yevick volume fraction whose ``S(0.02) - 1`` equals that of the decoupling form with the same ``K`` and ``R_eff``.

        Use when: you need the volume fraction that a Percus-Yevick interaction of strength ``K`` stands for.
        """
        from scipy.optimize import brentq
        from molass.SAXS.Theory.DjKinning1984 import S
        from molass.SAXS.Theory.SolidSphere import phi
        q = np.array([self.Q_CAL])
        target = -self.K * float(phi(q, 2 * self.R_eff)[0])
        return float(brentq(lambda eta: float(S(q, self.R_eff, eta)[0]) - 1 - target, 1e-9, 0.45))

    def factor(self, qv, x):
        """``S(q, frame)``, shape ``(len(qv), len(x))``, for the relative concentrations ``x`` (1 at the peak total concentration).

        Use when: you want the structure factor of this interaction itself.
        """
        qv, x = np.asarray(qv, float), np.asarray(x, float)
        if self.kind == "hard_sphere":
            from molass.Testing.Interparticle import hard_sphere_B
            return 1 + hard_sphere_B(qv, np.ones_like(qv), self.K, self.R_eff)[:, None] * x[None, :]
        from molass.SAXS.Theory.DjKinning1984 import S
        eta = self.eta_peak() * x
        out = np.ones((len(qv), len(x)))
        for j in np.flatnonzero(eta > 1e-9):
            out[:, j] = S(qv, self.R_eff, eta[j])
        return out


@dataclass
class Species:
    """One species: Gaussian elution (``amp``, ``center`` and ``sigma`` in XR frames), scattering mass
    ``mass`` and radius of gyration ``rg``, UV extinction at 280 nm ``eps280``, nucleic-acid
    contribution ``na`` and turbidity ``turb`` of the UV spectrum.

    ``shape`` (default ``"sphere"``) is the form factor, see :func:`shape_profile`: ``"ellipsoid"``,
    ``"cylinder"``, ``"chain"`` or a callable ``f(q, rg)``; ``shape_arg`` is its extra parameter
    (ellipsoid axial ratio, cylinder length/radius). ``rg`` sets the scale in every case.

    For another elution shape than a Gaussian, make the species with :meth:`from_curve`
    (``elution_curve``, a function of the frames with peak 1, then replaces the Gaussian)."""
    amp: float
    center: float
    sigma: float
    mass: float
    rg: float
    eps280: float = 1.0
    na: float = 0.0
    turb: float = 0.01
    shape: object = "sphere"
    shape_arg: float = None
    elution_curve: object = None

    @classmethod
    def from_curve(cls, curve, rg, amp=1.0, mass=1.0, frames=XR_FRAMES, **kwargs):
        """A species whose elution is any curve, for example an EDM or EGH curve fitted to real data (molass-library#489).

        Use when: a simulated species needs a fronting or tailing elution, not a Gaussian.

        Parameters
        ----------
        curve : callable ``f(frames)`` or ``('edm', params)``
            The elution shape; its scale does not matter (peak 1 on ``frames``, then times ``amp``). ``params`` of EDM are
            ``(tI, u, a, b, e, Dz, c_inj)`` (``upgrade('edm')`` gives ``(t0, u, a, b, e, Dz, c_inj)`` in ``xr_ccurves[k].params``).
        rg, amp, mass : float
            As for :class:`Species`.
        frames : array-like, optional
            The XR frames of the simulation (their range fixes the peak); give ``like.xr.jv`` with ``simulate_ssd(like=...)``.
        **kwargs
            The other fields (``eps280``, ``shape``, ...). ``center`` and ``sigma`` are set from the curve.
        """
        if isinstance(curve, tuple) and curve[0] == "edm":
            from molass.SEC.Models.EdmFunction import edm_curve
            tI, u, a, b, e, Dz, c_inj = curve[1]

            def raw(f):
                return edm_curve(np.asarray(f, float), tI=tI, u=u, a=a, b=b, e=e, Dz=Dz, c_inj=c_inj)
        elif callable(curve):
            raw = curve
        else:
            raise TypeError("curve must be a function of the frames or ('edm', params)")
        frames = np.asarray(frames, float)
        fine = np.linspace(frames.min(), frames.max(), 10 * len(frames))
        y = np.clip(np.nan_to_num(np.asarray(raw(fine), float)), 0, None)
        peak = y.max()
        if not peak > 0:
            raise ValueError("the curve is zero on these frames")
        center = float(fine[np.argmax(y)])
        sigma = float(np.sqrt(np.sum(y * (fine - np.sum(y * fine) / y.sum()) ** 2) / y.sum()))
        return cls(amp=amp, center=center, sigma=sigma, mass=mass, rg=rg,
                   elution_curve=lambda f: np.nan_to_num(np.asarray(raw(f), float)) / peak, **kwargs)

    def spectrum(self, wv=WV):
        return self.eps280 * (protein(wv) / protein(280.0) + self.na * nucleic(wv) + self.turb * scatter(wv))

    def elution(self, f):
        if self.elution_curve is not None:
            return self.amp * self.elution_curve(f)
        return self.amp * np.exp(-0.5 * ((f - self.center) / self.sigma) ** 2)


def truth_curves(truth, frames):
    """The elution curve of every species of a simulation on the XR ``frames``, ordered by their ``center`` (molass-library#489).

    Use when: you want to give a decomposition the concentration curves the data were simulated with (``decomp.with_ccurves``).

    ``truth`` is ``ssd.simulation_truth`` of :func:`simulate_ssd`. Returns a list of arrays.
    """
    frames = np.asarray(frames, float)
    return [np.asarray(s.elution(frames), float) for s in sorted(truth.species, key=lambda s: s.center)]


def clean_signals(species, uv_late=0.0, slope=SLOPE, intercept=INTERCEPT,
                  qv=QV, wv=WV, xr_frames=XR_FRAMES, uv_frames=UV_FRAMES, interaction=None):
    """The noise-free XR matrix ``I(q, frame)`` and UV matrix ``A(wavelength, frame)``; ``interaction`` (an :class:`Interaction`) acts on XR."""
    I = np.zeros((len(qv), len(xr_frames)))
    A = np.zeros((len(wv), len(uv_frames)))
    f_uv = (uv_frames - intercept) / slope - uv_late        # the XR frame whose material is at each UV frame
    curves = [s.elution(xr_frames) for s in species]
    total = np.sum(curves, axis=0)
    for s, c in zip(species, curves):
        part = (s.mass * c)[None, :] * shape_profile(s.shape, s.rg, qv, s.shape_arg)[:, None]
        if interaction is not None:
            x = (total if interaction.through == "total" else c) / total.max()
            part = part * interaction.factor(qv, x)
        I += part
        A += UV_SCALE * s.spectrum(wv)[:, None] * s.elution(f_uv)[None, :]
    return I, A


def simulate_ssd(species, uv_late=0.0, noise=1.0, seed=0, slope=None, intercept=None,
                 qv=None, wv=None, xr_frames=None, uv_frames=None,
                 xr_sigma=None, xr_noise_ratio=None, uv_sigma=None, trimmed=True, xr_error_model=None,
                 interaction=None, like=None):
    """A SecSaxsData of simulated data with known truth, built with ``SecSaxsData.from_arrays``.

    Use when: you need known-truth simulated SEC-SAXS data (species with chosen Rg, elution and noise) to test a method against the truth.

    Parameters
    ----------
    species : list of Species
        The species.
    uv_late : float, optional
        The UV trace is this many XR frames later than the nominal mapping says (a mapping
        error to be recovered); default 0 (the nominal mapping is exact).
    noise : float, optional
        Scale of the Gaussian noise (1 is the level of SAMPLE1); 0 gives noise-free data.
    seed : int, optional
        Seed of the noise.
    slope, intercept : float, optional
        The nominal UV->XR mapping ``uv_frame = slope * xr_frame + intercept`` (default: the mapping of ``like``, else SAMPLE1's).
    qv, wv, xr_frames, uv_frames : array-like, optional
        The axes; default is the axes of ``like``, else the SAMPLE1 geometry (984 q-values, 254 wavelengths,
        XR frames 0-240, UV frames 3-351).
    xr_sigma : float or array-like, optional
        Stated error of the XR intensities, a scalar or one value per q-point (default ``SIGMA_XR``). The
        error written to the data is ``max(noise, 1e-3) * xr_sigma``. A q-dependent error (rising at both
        ends of the q range, as in measured data) is needed by the automatic trimming.
    xr_noise_ratio : float or array-like, optional
        Scatter of the XR noise relative to its stated error, a scalar or one value per q-point
        (default 1). Real data may scatter much less than their stated error at the first q-points.
    uv_sigma : float, optional
        Noise of the UV intensities (default ``SIGMA_UV``), multiplied by ``noise``.
    trimmed : bool, optional
        Mark the data as trimmed (default). Use ``False`` to let ``trimmed_copy()`` trim them.
    xr_error_model : callable, "sedlak" or "like", optional
        Photon-counting error model of the XR data (molass-library#390): a function ``f(I, qv)`` that returns the
        standard error with the shape of the noise-free intensity matrix ``I`` (for example
        ``functools.partial(molass.SAXS.ErrorModel.sedlak_sigma, scale=30)``), or ``"sedlak"`` for
        :func:`molass.SAXS.ErrorModel.sedlak_sigma` with its default synchrotron values (fit ``scale`` to real data with
        :func:`molass.SAXS.ErrorModel.calibrate_scale`). ``"like"`` takes the stated error of ``like``. The sigma is both the noise
        (times ``noise``) and the stated error; it replaces ``xr_sigma`` and ``xr_noise_ratio`` (giving them as well
        is an error). The error then follows the intensity of each frame instead of being the same for all frames.
    interaction : Interaction, optional
        A concentration-dependent structure factor (molass-library#489).
    like : SecSaxsData, optional
        Simulate on the geometry of these data (their q, XR frames, UV axes and UV mapping), usually ``real_ssd.trimmed_copy()``
        (molass-library#489). The species ``center`` / ``sigma`` / curve are then in its XR frame numbers.

    Returns
    -------
    ssd : SecSaxsData
        Marked as trimmed (unless ``trimmed=False``) and corrected (the simulation has no baseline). The truth is attached
        as ``ssd.simulation_truth`` with ``species``, ``uv_late``, ``mapping`` (the nominal
        ``(slope, intercept)``), ``true_mapping`` (``(slope, intercept)`` of the mapping that
        matches the data, i.e. the nominal one shifted by ``uv_late`` XR frames) and ``interaction``.
    """
    from molass.DataObjects import SecSaxsData as SSD
    if like is not None:
        qv = np.asarray(like.xr.qv, float) if qv is None else qv
        xr_frames = np.asarray(like.xr.jv) if xr_frames is None else xr_frames
        if like.uv is not None:
            wv = np.asarray(like.uv.iv, float) if wv is None else wv
            uv_frames = np.asarray(like.uv.jv) if uv_frames is None else uv_frames
            if slope is None or intercept is None:
                mapping = like.get_mapping()
                slope = float(mapping.slope) if slope is None else slope
                intercept = float(mapping.intercept) if intercept is None else intercept
        else:
            uv_frames = xr_frames if uv_frames is None else uv_frames
            slope, intercept = 1.0 if slope is None else slope, 0.0 if intercept is None else intercept
    qv = QV if qv is None else qv
    wv = WV if wv is None else wv
    xr_frames = XR_FRAMES if xr_frames is None else xr_frames
    uv_frames = UV_FRAMES if uv_frames is None else uv_frames
    slope = SLOPE if slope is None else slope
    intercept = INTERCEPT if intercept is None else intercept
    I, A = clean_signals(species, uv_late, slope, intercept, qv, wv, xr_frames, uv_frames, interaction=interaction)
    rng = np.random.default_rng(seed)
    if xr_error_model is not None:
        if xr_sigma is not None or xr_noise_ratio is not None:
            raise ValueError("xr_error_model replaces xr_sigma and xr_noise_ratio; give one or the other")
        if isinstance(xr_error_model, str) and xr_error_model == "like":
            if like is None or like.xr.E is None:
                raise ValueError("xr_error_model='like' needs like= with a stated error")
            sigma = np.asarray(like.xr.E, float)
        else:
            if isinstance(xr_error_model, str) and xr_error_model == "sedlak":
                from molass.SAXS.ErrorModel import sedlak_sigma as xr_error_model
            sigma = np.asarray(xr_error_model(I, np.asarray(qv)), dtype=float)
        if sigma.shape != I.shape:
            raise ValueError(f"xr_error_model must return an array of the shape of the intensity matrix {I.shape}")
        ratio = 1.0
    else:
        sigma = SIGMA_XR if xr_sigma is None else np.asarray(xr_sigma, dtype=float)
        ratio = 1.0 if xr_noise_ratio is None else np.asarray(xr_noise_ratio, dtype=float)
        if np.ndim(sigma) == 1:
            sigma = sigma[:, None]
        if np.ndim(ratio) == 1:
            ratio = ratio[:, None]
    I = I + noise * sigma * ratio * rng.standard_normal(I.shape)
    A = A + noise * (SIGMA_UV if uv_sigma is None else uv_sigma) * rng.standard_normal(A.shape)
    E = np.broadcast_to(max(noise, 1e-3) * sigma, I.shape).copy()
    ssd = SSD.from_arrays(I, np.asarray(qv), E, xr_jv=np.asarray(xr_frames),
                          uv_M=A, uv_wv=np.asarray(wv), uv_jv=np.asarray(uv_frames), trimmed=trimmed)
    ssd.simulation_truth = SimpleNamespace(
        species=list(species), uv_late=uv_late, mapping=(slope, intercept),
        true_mapping=(slope, intercept + slope * uv_late), interaction=interaction)
    return ssd


def continuum_species(rg_start, rg_end, center_start, center_end, n=40, envelope=None, sigma=6.0,
                      height=2.0, mass=1.0, shape="sphere", shape_arg_start=None, shape_arg_end=None, **species_kwargs):
    """Species that sample a continuous distribution: Rg changes smoothly along the elution.

    ``n`` species with Gaussian elution (``sigma`` frames) whose centres are spread uniformly over
    ``[center_start, center_end]``; the radius of gyration (and, if given, the shape parameter) changes
    linearly from the first to the last centre. For a known-truth benchmark of "distinct species or a
    continuum?" (use ``n`` large enough that neighbouring centres are much closer than ``sigma``).

    Amplitude convention: the amplitudes are scaled so that the *summed* elution profile follows
    ``height * envelope(centre)``, i.e. its maximum is about ``height`` (times ``mass``) whatever ``n`` and
    ``sigma`` are (the sum of Gaussians spaced ``d`` apart is ``amp * sigma * sqrt(2 pi) / d``).

    Parameters
    ----------
    rg_start, rg_end : float
        Radius of gyration at the first and the last centre.
    center_start, center_end : float
        Elution centres (XR frames) of the first and the last species.
    n : int, optional
    envelope : callable, optional
        ``envelope(centres)`` returns the relative weights (maximum about 1); default a Gaussian at the
        middle of the range with a standard deviation of 27.5 % of its width.
    sigma : float, optional
        Elution sigma of each species in frames (default 6).
    height : float, optional
        Height of the summed elution profile at the envelope maximum (default 2).
    mass : float, optional
    shape : str or callable, optional
        As for :class:`Species`.
    shape_arg_start, shape_arg_end : float, optional
        Shape parameter (ellipsoid axial ratio, cylinder length/radius) at the first and the last centre.
    **species_kwargs
        Passed to every :class:`Species` (``eps280``, ``na``, ``turb``).

    Returns
    -------
    list of Species
    """
    centres = np.linspace(center_start, center_end, n)
    if envelope is None:
        mid, span = 0.5*(center_start + center_end), abs(center_end - center_start)
        envelope = lambda c: np.exp(-0.5*((c - mid)/(0.275*span))**2)
    spacing = abs(centres[1] - centres[0])
    amp = height*spacing/(sigma*np.sqrt(2*np.pi))*np.asarray(envelope(centres), dtype=float)
    t = np.linspace(0.0, 1.0, n)
    rg = rg_start + (rg_end - rg_start)*t
    if shape_arg_start is None:
        arg = [None]*n
    else:
        arg = shape_arg_start + ((shape_arg_start if shape_arg_end is None else shape_arg_end) - shape_arg_start)*t
    return [Species(amp=float(a), center=float(c), sigma=sigma, mass=mass, rg=float(r), shape=shape,
                    shape_arg=None if x is None else float(x), **species_kwargs)
            for a, c, r, x in zip(amp, centres, rg, arg)]
