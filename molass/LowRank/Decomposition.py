"""
    LowRank.LowRankInfo.py

    This module contains the class LowRankInfo, which is used to store information
    about the components of a SecSaxsData, which is mathematically interpreted as
    a low rank approximation of a matrix.
"""
from importlib import reload
from contextlib import contextmanager
from collections import namedtuple
import warnings
import numpy as np
from molass.Global.DidYouMean import DidYouMeanMixin

# Named results of Decomposition.get_xr_matrices() / get_uv_matrices() (molass-library#444). Tuples, so ``M, C, P, Pe = ...`` and ``[2]`` keep working.
# Note the order: C comes before P (the stored order since the first release), the reverse of M ~ P C.
XrMatrices = namedtuple('XrMatrices', ['M', 'C', 'P', 'Pe'])
UvMatrices = namedtuple('UvMatrices', ['M', 'C', 'P', 'Pe'])

class Decomposition(DidYouMeanMixin):
    """
    A class to store the result of decomposition which is a low rank approximation.

    The result includes both components of X-ray and UV data and their associated information.

    Attributes
    ----------
    ssd : SecSaxsData
        The SecSaxsData object from which the decomposition was performed.
    xr : XrData
        The XrData object from the SecSaxsData.
    xr_icurve : Curve
        The i-curve used for the decomposition of the X-ray data.
    xr_ccurves : list of Curve
        The component curves for the X-ray data.
    xr_ranks : list of int or None
        The ranks for each component of the X-ray data. If None, default ranks are used.
    uv : UvData
        The UvData object from the SecSaxsData.
    uv_icurve : Curve
        The i-curve used for the decomposition of the UV data.
    uv_ccurves : list of Curve
        The component curves for the UV data.
    uv_ranks : list of int or None
        The ranks for each component of the UV data. If None, default ranks are used.
    mapping : MappingInfo
        The mapping information between the X-ray and UV data.
    mapped_curve : MappedCurve or None
        The mapped curve from the X-ray to UV domain. If None, it can be computed when needed.
    paired_ranges : list of PairedRange or None
        The paired ranges for the X-ray and UV data. If None, it can be computed when needed.
    num_components : int
        The number of components in the decomposition.
    """

    def __init__(self, ssd, xr_icurve, xr_ccurves, uv_icurve, uv_ccurves, mapped_curve=None, paired_ranges=None, **kwargs):
        """
        Initialize the Decomposition object.

        Parameters
        ----------
        ssd : SecSaxsData
            The SecSaxsData object from which the decomposition was performed.
        xr_icurve : Curve
            The i-curve used for the decomposition of the X-ray data.
        xr_ccurves : list of Curve
            The component curves for the X-ray data.
        uv_icurve : Curve
            The i-curve used for the decomposition of the UV data.
        uv_ccurves : list of Curve
            The component curves for the UV data.
        mapped_curve : MappedCurve, optional
            The mapped curve from the X-ray to UV domain. If None, it can be computed when needed.
        paired_ranges : list of PairedRange, optional
            The paired ranges for the X-ray and UV data. If None, it can be computed when needed.
        kwargs : dict, optional
            Additional keyword arguments (not used).
        """
        if uv_ccurves is None:
            pass
        elif len(xr_ccurves) != len(uv_ccurves):
            raise ValueError(
                f"XR decomposition produced {len(xr_ccurves)} components "
                f"but UV produced {len(uv_ccurves)}. "
                f"Check data quality or specify num_components explicitly."
            )
        self.num_components = len(xr_ccurves)
        self.ssd = ssd

        self.xr = ssd.xr
        self.xr_icurve = xr_icurve
        self.xr_ccurves = xr_ccurves
        self.xr_ranks = None

        self.uv = ssd.uv
        self.uv_icurve = uv_icurve
        self.uv_ccurves = uv_ccurves
        self.uv_ranks = None
 
        self._estimated_mapping = ssd.get_mapping()
        self.mapped_curve = mapped_curve
        self.paired_ranges = paired_ranges

        self.guinier_objects = None
        self.bounded_lrf_info = None
        # How the rank-2 (interparticle) components are corrected: 'soft_bounded' (default) or 'bounded' (see set_rank2_method)
        self.rank2_method = 'soft_bounded'
        self._soft_bounded_cache = None         # (key, corrected P, info): the refinement is costly, get_xr_matrices() is called often
        self.rank2_options = {}
        self.soft_bounded_info = None
        self.model = xr_ccurves[0].model
        # Short description of how this decomposition was made (e.g.
        # 'quick decomposition'); shown by plot_components(title='auto').
        self.method_label = None
        self._optimizer_rgs = kwargs.get('optimizer_rgs', None)
        # The full optimized parameter vector (baselines, mapping, scales, ...) of a result loaded from a rigorous
        # job (set by load_rigorous_result). Not carried across upgrade() or other copies: they are other models
        # or other curves. score() evaluates it instead of re-deriving the parameters (molass-library#394).
        self._rigorous_params = None
        # Set by upgrade(..., match_curves=True): how well the new curves matched the source ones (None otherwise).
        self.match_curves_info = None
        # The decomposition the rigorous run started from (set by load_rigorous_result): the optimizer of that run
        # was built from it, so score() builds its optimizer from it too.
        self._rigorous_basis = None
        # Which components may front in the rigorous stage (one bool each; None until decided, see
        # molass.Rigorous.FrontingPolicy, molass-library#350).
        self.fronting_flags = None
        # What the analyst stated to quick_decomposition(): {name: {'value', 'source'}} (LowRank/Stance.py, DEFAULTS_PRINCIPLES.md)
        self.stance = {}
        # Messages of the last check of an upgrade against its source and the stance (LowRank/Stance.py check_upgrade)
        self.stance_report = []

    def with_ccurves(self, curves):
        """A copy of this decomposition that uses these XR elution curves, for example the true ones of a simulation (molass-library#489).

        Use when: you want the profiles for concentration curves of your own (the "oracle" curve of a known-truth study).

        Parameters
        ----------
        curves : list
            One per component, each a component curve, an array on ``xr_icurve.x`` (the frames) or a function of the frames. Give them on a
            common scale (concentrations): their areas are what :meth:`get_proportions` reads.

        Returns
        -------
        Decomposition
            A new decomposition with the same ranks and rank-2 method and empty caches; this one is unchanged. It is for reading profiles
            and diagnostics: curves that are not an elution model cannot be optimized rigorously.

        Example
        -------
        ::

            from molass.Testing import truth_curves
            d = decomp.with_ccurves(truth_curves(ssd.simulation_truth, decomp.xr_icurve.x))
            d.set_rank2_method('soft_bounded', refine_c=False)     # keep the true curve as it is in the rank-2 step
            M, C, P, Pe = d.get_xr_matrices()
        """
        from molass.LowRank.ComponentCurve import ComponentCurve, TabulatedCurve
        if len(curves) != self.num_components:
            raise ValueError(f"curves must have one entry per component ({self.num_components}), got {len(curves)}")
        x = np.asarray(self.xr_icurve.x, float)
        new_curves = []
        for curve in curves:
            if not isinstance(curve, ComponentCurve):
                y = np.asarray(curve(x) if callable(curve) else curve, float)
                if y.shape != x.shape:
                    raise ValueError(f"a curve given as values needs one per frame ({len(x)}), got {y.shape}")
                curve = TabulatedCurve(x, y)
            new_curves.append(curve)
        new_decomp = self.copy_with_new_components(new_curves, self.uv_ccurves)
        new_decomp.method_label = f"{self.method_label} + given curves" if self.method_label else "given curves"
        return new_decomp

    def copy_with_new_components(self, xr_ccurves, uv_ccurves, **kwargs):
        """
        Create a new Decomposition with new component curves.

        Parameters
        ----------
        xr_ccurves : list of Curve
            The new component curves for the X-ray data.
        uv_ccurves : list of Curve
            The new component curves for the UV data.

        Returns
        -------
        Decomposition
            A new Decomposition object with the specified component curves.
        """
        new_decomp = Decomposition(self.ssd, self.xr_icurve, xr_ccurves, self.uv_icurve, uv_ccurves, self.mapped_curve, self.paired_ranges, **kwargs)
        
        # Preserve expensive cached computations (issue #220)
        # The Rg curve is a property of the data, not the elution model,
        # so it should transfer across model upgrades automatically.
        if hasattr(self, '_rgcurve') and self._rgcurve is not None:
            new_decomp._rgcurve = self._rgcurve
        else:
            # Lazy fallback: store parent reference so get_rg_curve() can
            # inherit the result without recomputing (same XR data).
            new_decomp._parent = self

        # Always track the EGH source decomposition so that auto-constraints
        # (e.g. LumpingConstraint) can use curve-fit peak positions rather than
        # physics-model positions that may differ slightly after upgrade().
        # Used by optimize_rigorously(method='DE') in RigorousImplement.py.
        new_decomp._source_decomp = self
        new_decomp.method_label = f"{self.method_label} + model upgrade" if self.method_label else "model upgrade"

        # xr_ranks is a per-component choice, not a per-model one -- carry it
        # across upgrade() the same way _rgcurve is carried (component count
        # is unchanged by upgrade(), so the length always still matches).
        if self.xr_ranks is not None:
            new_decomp.xr_ranks = self.xr_ranks
        new_decomp.rank2_method = self.rank2_method
        new_decomp.rank2_options = dict(self.rank2_options)
        if self.fronting_flags is not None:
            new_decomp.fronting_flags = list(self.fronting_flags)
        new_decomp.stance = {k: dict(v) for k, v in self.stance.items()}

        return new_decomp

    @property
    def source_decomp(self):
        """The EGH decomposition this was upgraded from, or ``None`` if not an upgrade result.

        Set automatically by :meth:`copy_with_new_components` when :meth:`upgrade` is called.
        Useful for recovering EGH-based peak positions after a physics-model upgrade
        changes the curve shapes (e.g. for :class:`~molass.Rigorous.LumpingConstraint`).
        """
        return getattr(self, '_source_decomp', None)

    @property
    def xr_components(self):
        """Alias for ``xr_ccurves`` — the XR **elution-curve** parameter objects.

        Returns a list of :class:`~molass.LowRank.ComponentCurve.ComponentCurve`
        (one per component). Each holds the EGH parameters ``[H, tR, sigma, tau]``
        of the elution curve only — these objects do **not** carry per-component
        scattering profiles ``P[:, i]`` and cannot compute Rg.

        For per-component scattering profiles or Rg-capable objects, use:

        - :meth:`get_xr_matrices` — returns the ``XrMatrices`` namedtuple ``(M, C, P, Pe)`` of numpy arrays (access by name: ``.P``, ``.C``).
        - :meth:`get_xr_components` — returns ``XrComponent`` objects with
          ``get_guinier_object()`` and ``get_jcurve_array()``.
        """
        return self.xr_ccurves

    @property
    def uv_components(self):
        """Alias for ``uv_ccurves`` — the UV **elution-curve** parameter objects.

        Same caveat as :attr:`xr_components`: these are
        :class:`~molass.LowRank.ComponentCurve.ComponentCurve` instances
        carrying only EGH elution parameters, not UV spectra.
        For per-component UV spectra, use :meth:`get_uv_matrices`.
        """
        return self.uv_ccurves

    def get_num_components(self):
        """
        Get the number of components.

        Returns
        -------
        int
            The number of components in the decomposition.
        """
        return self.num_components

    def get_guinier_objects(self, debug=False):
        """
        Get the list of Guinier objects for the XR components.

        Use when: you need the Guinier fit object (Rg, I0, window, ``describe()``) of each component.

        Returns
        -------
        list of Guinier
            The list of Guinier objects for each XR component.

        See also
        --------
        get_rgs : the Rg values only.
        get_rg_info : the Guinier window and fit quality of each component as plain dicts (#488).
        """
        if self.guinier_objects is None:
            xr_components = self.get_xr_components(debug=debug)
            self.guinier_objects = [c.get_guinier_object() for c in xr_components]
        return self.guinier_objects

    def get_rgs(self):
        """
        Get the list of Rg values for the XR components.

        Use when: you need the Rg of each component.

        Returns
        -------
        rgs : list of float, length n_components
            Radius of gyration in **Ångströms (Å)** for each XR component,
            in the same order as ``get_xr_components()``.
            If Guinier fitting fails for a component, ``float('nan')`` is
            returned for that position (never ``None``), so the result is
            always safe to use in numeric / numpy operations.

            Guard pattern::

                import math
                for i, rg in enumerate(decomp.get_rgs()):
                    if math.isnan(rg):
                        print(f"Component {i+1}: Guinier fit failed")
                    else:
                        print(f"Component {i+1}: Rg = {rg:.2f} Å")

        See also
        --------
        get_rg_info : the Guinier window (q range, point indices, q*Rg at its upper end), the estimator and the fit score behind each Rg (#488).
        get_guinier_objects : the Guinier object of each component (``print(obj.describe())``).
        second_direction_report : the Rg inflation caveat, when the Rg of a rank-2 component looks too large.
        """
        return [sv.Rg if sv.Rg is not None else float('nan')
                for sv in self.get_guinier_objects()]

    def get_rg_info(self):
        """The Guinier window behind each Rg of :meth:`get_rgs`, per component and at the current ranks (#488).

        Use when: you need the Guinier window (q range, indices, q*Rg) behind the Rg of a component, or the Rg of a data set and of its simulation disagree.

        The window decides the Rg (on the SAMPLE3 data it starts at index 23, q about 0.022, not at the lowest q), and it can differ between
        a real data set and a simulation of it, so a mismatch of Rg is first a question about the window.

        Returns
        -------
        list of dict
            One dict per component, in the order of ``get_xr_components()``, with ``component`` (0-based), ``rank``, ``Rg`` (Å, ``nan`` if the fit failed),
            ``rg_rank1`` (the Rg of the rank-1, uncorrected profile: equal to ``Rg`` at rank 1, and the number to read next to it for a rank-2 component, molass-library#487),
            ``min_q`` and ``max_q`` (1/Å) of the window, ``start`` and ``stop`` (indices into ``decomp.xr.qv``, ``stop`` exclusive; ``None`` when there is no window),
            ``n_points``, ``qrg_max`` (``max_q * Rg``), ``rg_source`` (``'legacy'``, ``'legacy_relaxed'``, ``'denss'`` or ``'fallback'``), ``score`` and ``low_score``
            (True when the Rg depends on the window; compare conventions with :func:`molass.Guinier.rg_conventions`).

        Example
        -------
        ::

            for info in decomp.get_rg_info():
                print(info['component'], info['Rg'], info['min_q'], info['max_q'], info['qrg_max'])

        See also
        --------
        get_rgs : only the Rg values.
        rank2_report : the Rg of a rank-2 component under two Guinier conventions.
        """
        ranks = self.xr_ranks or [1] * self.num_components
        rg_rank1 = self._rank1_rgs() if any(int(r) == 2 for r in ranks) else None
        info = []
        for k, obj in enumerate(self.get_guinier_objects()):
            iv = obj._interval()
            rg = obj.Rg if obj.Rg is not None else float('nan')
            start, stop = getattr(obj, 'guinier_start', None), getattr(obj, 'guinier_stop', None)
            info.append(dict(component=k, rank=int(ranks[k]), Rg=float(rg), rg_rank1=float(rg) if rg_rank1 is None else rg_rank1[k],
                             min_q=iv['min_q'], max_q=iv['max_q'],
                             start=None if start is None else int(start), stop=None if stop is None else int(stop),
                             n_points=iv['n_points'], qrg_max=iv['qrg_max'], rg_source=obj.rg_source,
                             score=None if obj.score is None else float(obj.score), low_score=bool(obj.low_score)))
        return info

    def diagnostics(self, run=False):
        """The reports that apply to this decomposition now, with the call to make and the status of each; ``run=True`` shows their headlines side by side (molass-library#491).

        Use when: you do not know which of the second-direction, recommended-ranks, rank-2 and ranks-hint reports answers your question or applies now, or you want to know whether they agree.
            Also when an Rg looks too large or inflated (the Rg inflation caveat).

        Returns a :class:`~molass.Diagnostics.DiagnosticsMenu` (``print()`` shows it). Each line is a report with its call filled in for this decomposition (for example
        ``decomp.second_direction_report(frames=decomp.get_component_windows()[0])``), what it tells, a cost note and a status (``applicable``, ``not applicable (reason)`` or
        ``already computed (cached)``). With ``run=True`` the applicable reports run (tens of seconds for several components), their headlines are listed per component and the
        **disagreements** (for example a ranks hint of 2 against the verdict ``not_c2``) are named. The decomposition is not changed. The reports of the data are in ``decomp.ssd.diagnostics()``.

        See also
        --------
        second_direction_report, recommend_ranks, rank2_report, get_rg_info : the reports of the menu.
        molass.Diagnostics.register : add a report to the menu.
        """
        from molass.Diagnostics import diagnostics
        return diagnostics(self, run=run)
    def check_sec_order(self, rgcurve=None, tolerance=2.0, compute_rg_curve=False):
        """Check whether the component Rgs are SEC-conformant.

        Use when: you want to know whether the component Rgs follow the SEC elution order (larger first).

        In size-exclusion chromatography larger particles elute first, so the component
        Rgs should decrease with elution order, and each component's Rg should resemble
        the Rg curve at its peak position. The rigorous objective penalizes reversals
        with the same tolerance.

        Parameters
        ----------
        rgcurve : RgCurve, optional
            Rg curve to compare against. If omitted, a cached one is used when available
            (see :attr:`has_rg_curve`); nothing is computed unless ``compute_rg_curve``.
        tolerance : float, optional
            Allowed Rg reversal between adjacent components in Å. Default 2.0.
        compute_rg_curve : bool, optional
            If True and no Rg curve is cached, compute it (slow: one Guinier fit per frame).

        Returns
        -------
        report : molass.LowRank.SecOrder.SecOrderReport
            ``report.ordered`` (bool, also its truthiness), ``rgs``, ``positions``,
            ``rg_curve_values`` and ``relative_deviations`` (None without an Rg curve),
            and ``violations`` as ``(i, i+1, reversal_in_A)``. ``print(report)`` gives a table.

        Examples
        --------
        ::

            report = decomp.check_sec_order(rgcurve=rgcurve)
            print(report)
            if not report:
                print(report.violations)
        """
        from molass.LowRank.SecOrder import check_sec_order_impl
        return check_sec_order_impl(self, rgcurve=rgcurve, tolerance=tolerance,
                                    compute_rg_curve=compute_rg_curve)

    def get_channel_consistency(self):
        """Check UV/XR proportion consistency across decomposition channels.

        Computes the area fraction of each component in the XR and UV
        elution curves and reports the maximum absolute difference.

        Returns
        -------
        result : ChannelConsistency
            A namedtuple with fields:

            - ``inconsistency`` (float): max |XR_frac_i - UV_frac_i|
              across components. 0.0 = perfect agreement, 1.0 = completely
              different. Values above ~0.1 suggest the decomposition has
              assigned different proportions to UV and XR channels.
            - ``xr_fractions`` (list of float): area fraction per XR component
            - ``uv_fractions`` (list of float): area fraction per UV component

        Examples
        --------
        ::

            cc = decomp.get_channel_consistency()
            print(f"Inconsistency: {cc.inconsistency:.3f}")
            if cc.inconsistency > 0.1:
                print("WARNING: UV/XR proportions diverged")
        """
        from collections import namedtuple
        ChannelConsistency = namedtuple('ChannelConsistency',
                                        ['inconsistency', 'xr_fractions', 'uv_fractions'])

        def _area_fractions(curves):
            areas = [np.trapezoid(c.y, c.x) for c in curves]
            total = sum(areas)
            if total == 0:
                return [0.0] * len(areas)
            return [a / total for a in areas]

        xr_frac = _area_fractions(self.xr_ccurves)
        uv_frac = _area_fractions(self.uv_ccurves)
        inconsistency = max(abs(x - u) for x, u in zip(xr_frac, uv_frac))

        return ChannelConsistency(
            inconsistency=inconsistency,
            xr_fractions=xr_frac,
            uv_fractions=uv_frac,
        )

    def get_lrf_residual(self, debug=False):
        """Relative Frobenius-norm LRF reconstruction residual ``||M - PC|| / ||M||``.

        A cheap, general-purpose decomposition-quality signal, independent of
        any shape/Kratky diagnostic. Found (molass-researcher experiment 41c)
        to reliably worsen for objectively bad decompositions (under-fitting/
        merging real components, or a bad local optimum) even in cases where
        other per-component diagnostics look unremarkable -- use alongside
        :meth:`get_kratky_shape_match`'s ``peak_spread``, not instead of it; the
        two were found to catch *different* kinds of problems.

        Returns
        -------
        float

        Examples
        --------
        ::

            residual = decomp.get_lrf_residual()
            if residual > 0.1:
                print("Decomposition fit looks questionable -- check num_components/proportions")
        """
        M, C, P = self.get_xr_matrices(debug=debug)[0:3]
        return float(np.linalg.norm(M - P @ C) / np.linalg.norm(M))

    def get_residuals(self, error_weighted=True, min_fraction=0.05):
        """Residual of the **measured** XR matrix against the decomposition (molass-library#392).

        :meth:`get_xr_matrices` returns the rank-k denoised matrix, so its residual is white by construction and cannot
        tell whether k is enough. Here the elution curves ``C`` of the decomposition are used with the scattering
        profiles ``P`` solved by least squares against the measured matrix (``xr.M``, over the frames above
        ``min_fraction`` of the strongest frame), and the residual is ``xr.M - P @ C``.

        Parameters
        ----------
        error_weighted : bool, optional
            Divide by the stated error (default), i.e. return the residual in units of the stated error;
            ``False`` gives it in the units of the intensities. Needs ``xr.E`` when ``True``.
        min_fraction : float, optional
            Frames weaker than this fraction of the strongest frame are left out of the least-squares fit of ``P``
            (the residual is still returned for every frame).

        Returns
        -------
        numpy.ndarray, shape (n_q, n_frames)

        See Also
        --------
        get_residual_report : chi2, Durbin-Watson and a Shannon-limited AIC built on it.
        """
        from molass.LowRank.ResidualReport import compute_residuals
        return compute_residuals(self, error_weighted=error_weighted, min_fraction=min_fraction)[0]

    def get_residual_report(self, dmax=None, min_fraction=0.05, params_per_curve=4):
        """chi2, Durbin-Watson and a Shannon-limited AIC of the residual against the measured data (molass-library#392).

        Built on :meth:`get_residuals` over the frames above ``min_fraction`` of the strongest frame. Compare the
        reports of decompositions of the same data with different ``num_components`` (or models): the smallest k
        whose residual is white (Durbin-Watson along the elution about 2, chi2 about 1) is enough, and
        ``report_k.delta_aic(report_k_plus_1)`` is positive while the smaller model is preferred.

        Notes
        -----
        * Durbin-Watson is scale-free: the stated error x 0.5 or x 2 leaves it unchanged (chi2 changes by 4).
          Along q, measured reduced data have a plateau of about 1.8 at any rank (neighbouring points are
          correlated); along the elution about 2 is the reference.
        * The AIC counts the data as ``Ns = qmax * dmax / pi`` independent values per profile and not every q point:
          counting every q point favours k + 1 by hundreds of AIC units whatever the data (oversampling paradox,
          Rambo and Tainer 2025). ``aic_all_points`` shows that version for contrast.
        * Validated on simulated data only (molass-researcher experiment 58); not yet on real analyses.

        Parameters
        ----------
        dmax : float, optional
            Maximum particle dimension in Angstrom for the Shannon number. Default: 3.5 times the largest
            component Rg (``report.dmax_assumed`` is then ``True``); give the same ``dmax`` to the reports you compare.
        min_fraction : float, optional
        params_per_curve : int, optional
            Parameters of the elution curve of one component (4 for EGH).

        Returns
        -------
        molass.LowRank.ResidualReport.ResidualReport

        Examples
        --------
        ::

            r3 = decomp3.get_residual_report(dmax=110)
            r4 = decomp4.get_residual_report(dmax=110)
            print(r3, r4)
            r3.delta_aic(r4)       # > 0: k = 3 is enough
        """
        from molass.LowRank.ResidualReport import compute_residual_report
        return compute_residual_report(self, dmax=dmax, min_fraction=min_fraction, params_per_curve=params_per_curve)

    def get_curve_fit_report(self, min_fraction=0.05, regions=None):
        """Do the component curves describe the measured data? (molass-library#416)

        Per q region, ``s = sqrt(chi2/dof)`` in units of the stated error of the per-q-row least-squares fit with the
        component curves of this decomposition (``s_curves``), against a free SVD fit of the same rank (``s_free``).
        If ``s_free`` is about 1 and ``s_curves`` is well above it, the stated error is right and the *curves* are what does not
        describe the data (``report.misfit_regions()``). On SAMPLE3 the EGH curve gives up to about 5.6 near q = 0.035 where a
        free rank-1 fit gives 1.0-1.1. Compare with :meth:`~molass.DataObjects.XrData.XrData.error_scale`, the model-free noise
        scale.

        Parameters
        ----------
        min_fraction : float, optional
            Frames weaker than this fraction of the strongest frame are left out (as in :meth:`get_residuals`).
        regions : array-like of q edges, optional
            Default ``(0, 0.02, 0.04, 0.1, 0.2, inf)`` in 1/Angstrom.

        Returns
        -------
        molass.LowRank.ErrorScale.CurveFitReport
        """
        from molass.LowRank.ErrorScale import compute_curve_fit_report
        return compute_curve_fit_report(self, min_fraction=min_fraction, regions=regions)

    def get_kratky_shape_match(self, debug=False, qrg_window=None):
        """Compute a components x reference-shapes Kratky shape-match score matrix.

        Classifies each XR component's dimensionless Kratky curve against a
        small, fixed library of reference shapes (sphere, four ellipsoid
        eccentricities, three tri-axial ellipsoids, one long rod, a dumbbell
        of two beads, a dumbbell of two bead tetrahedra, a flexible Gaussian
        chain), returning a heuristic *relative* match score per shape plus a
        coarse category label -- see :mod:`molass.Kratky.ShapeMatch` for
        the full design rationale and important caveats (these are similarity
        scores, not validated structural fits, and should be read alongside
        :meth:`get_lrf_residual`).

        The row-normalized ``score_matrix`` only ranks the shapes of one
        component; ``raw_score_matrix`` / ``best_raw_scores`` say whether the
        best shape is a good match at all (``result.best_shape(k)`` gives both).

        Cached on first call (per ``qrg_window``).

        Parameters
        ----------
        debug : bool, optional
        qrg_window : tuple of float, optional
            (low, high) qRg window the curves are compared in; default
            ``molass.Kratky.ShapeMatch.QRG_MATCH_WINDOW``.

        Returns
        -------
        molass.Kratky.ShapeMatch.ShapeMatchResult

        Examples
        --------
        ::

            result = decomp.get_kratky_shape_match()
            print(result)
            name, relative, raw = result.best_shape(0)
            plot_result = decomp.plot_kratky_shape_match()
        """
        cached = getattr(self, '_kratky_shape_match', None)
        if cached is None or (qrg_window is not None and tuple(qrg_window) != cached.qrg_window):
            if debug:
                from importlib import reload
                import molass.Kratky.ShapeMatch
                reload(molass.Kratky.ShapeMatch)
            from molass.Kratky.ShapeMatch import compute_shape_match_scores

            qv = self.xr.qv
            _, _, P = self.get_xr_matrices(debug=debug)[0:3]
            sg_list = [c.get_guinier_object() for c in self.get_xr_components()]
            self._kratky_shape_match = compute_shape_match_scores(qv, P, sg_list, qrg_window=qrg_window)
        return self._kratky_shape_match

    def plot_kratky_shape_match(self, ax=None, debug=False, **kwargs):
        """Plot the :meth:`get_kratky_shape_match` result as a components x shapes heatmap.

        Parameters
        ----------
        ax : matplotlib.axes.Axes, optional
        debug : bool, optional
        **kwargs
            Passed to :func:`molass.Kratky.ShapeMatch.plot_shape_match`
            (e.g. ``on_dblclick``, ``show_shape_key``). On an interactive backend,
            double-clicking a heatmap cell overlays the two Kratky plots.

        Returns
        -------
        PlotResult

        Examples
        --------
        ::

            plot_result = decomp.plot_kratky_shape_match()
            plot_result.fig.show()
        """
        if debug:
            from importlib import reload
            import molass.Kratky.ShapeMatch
            reload(molass.Kratky.ShapeMatch)
        from molass.Kratky.ShapeMatch import plot_shape_match

        result = self.get_kratky_shape_match(debug=debug)
        return plot_shape_match(result, ax=ax, **kwargs)

    def plot_kratky_series(self, fig=None, debug=False, **kwargs):
        """Compare the Kratky curves of all XR components without choosing a model.

        Plots the curves as measured and normalized by each component's own
        main peak, with model-free descriptors in the legend -- see
        :func:`molass.Kratky.ShapeMatch.plot_kratky_series`.

        Parameters
        ----------
        fig : matplotlib.figure.Figure, optional
        debug : bool, optional
        **kwargs
            Passed to :func:`molass.Kratky.ShapeMatch.plot_kratky_series`.

        Returns
        -------
        PlotResult

        Examples
        --------
        ::

            plot_result = decomp.plot_kratky_series()
        """
        if debug:
            from importlib import reload
            import molass.Kratky.ShapeMatch
            reload(molass.Kratky.ShapeMatch)
        from molass.Kratky.ShapeMatch import plot_kratky_series

        result = self.get_kratky_shape_match(debug=debug)
        return plot_kratky_series(result, fig=fig, **kwargs)

    def get_kratky_curves(self):
        """The dimensionless Kratky curve of each XR component, without the shape library.

        ``(qRg, (qRg)^2 P(q)/I(0))`` per component (``None`` where the Rg is unavailable), the same
        curves as ``get_kratky_shape_match().kratky_curves`` but available at once: the shape match
        first builds a reference library that takes about 30 s (molass-library#374).

        Returns
        -------
        list of (ndarray, ndarray) or None
        """
        from molass.Kratky.ShapeMatch import kratky_curves_of
        P = self.get_xr_matrices()[2]
        sg_list = [c.get_guinier_object() for c in self.get_xr_components()]
        return kratky_curves_of(self.xr.qv, P, [sg.Rg for sg in sg_list], [sg.Iz for sg in sg_list])

    def get_reliable_rg(self, score_min=0.6, intensity_frac=0.05, rgcurve=None):
        """The reliable points of the data Rg curve: ``(frames, rgs)``, sorted by frame.

        The standard filters of :meth:`molass.Guinier.RgCurve.RgCurve.reliable` (Guinier score at least
        ``score_min``, finite Rg in ``(0, 99)``) plus an intensity floor: frames whose XR elution
        intensity is below ``intensity_frac`` of the maximum are dropped. The intensity is taken from
        this decomposition, so callers need not interpolate it themselves.

        Parameters
        ----------
        score_min : float, optional
        intensity_frac : float, optional
        rgcurve : RgCurve, optional
            The data Rg curve if already at hand; default :meth:`get_rg_curve`.

        Returns
        -------
        frames, rgs : np.ndarray

        Examples
        --------
        ::

            frames, rgs = decomp.get_reliable_rg()
        """
        if rgcurve is None:
            rgcurve = self.get_rg_curve()
        icurve = self.xr_icurve
        intensity = np.interp(rgcurve.frames, icurve.x, icurve.y)
        frames, rgs = rgcurve.reliable(score_min=score_min, intensity=intensity, intensity_frac=intensity_frac)
        order = np.argsort(frames)
        return frames[order], rgs[order]

    def get_component_extents(self):
        """The elution extent of each XR component: ``(mean_frame, sd_frames)``, in component order.

        The mean and standard deviation of the component's elution curve (the moment of
        ``component.get_icurve()``), the extent a component is drawn over in the continuity plot.

        Returns
        -------
        list of (float, float)
        """
        return [tuple(float(v) for v in c.get_icurve().get_moment().get_meanstd())
                for c in self.get_xr_components()]

    def get_component_windows(self, level=0.5, as_frame_numbers=False):
        """The frame window of each XR component: the frames where its elution curve is at least ``level`` of its maximum (molass-library#438).

        Use when: you need the frame window of each component (the ``frames=`` argument of per-peak analyses such as second_direction_report).

        The windows are what ``second_direction_report(frames=...)`` and the other per-peak analyses take, so
        ``decomp.second_direction_report(frames=decomp.get_component_windows()[k])`` works unchanged.

        Parameters
        ----------
        level : float, optional
            Fraction of the peak of the component curve (default 0.5, the half-maximum window).
        as_frame_numbers : bool, optional
            ``False`` (default): column indices of the (trimmed) ``xr.M``, which is what ``frames=`` expects. ``True``: the raw frame numbers of ``xr.jv``
            (the same window; for labels and plots).

        Returns
        -------
        list of (int, int)
            ``(start, stop)`` per component in component order, ``stop`` exclusive. The first kept q of the data is ``decomp.xr.qv[0]``: it decides
            whether a per-peak Guinier analysis can see the lowest q.

        See also
        --------
        second_direction_report : takes ``frames=`` of this form.
        """
        xr = self.xr
        windows = []
        for cc in self.xr_ccurves:
            x = np.asarray(cc.x, dtype=float)
            y = np.asarray(cc.get_y(x), dtype=float)
            idx = np.where(y >= level * y.max())[0]
            start, stop = int(x[idx[0]]), int(x[idx[-1]]) + 1
            if as_frame_numbers:
                start, stop = int(xr.jv[start]), int(xr.jv[stop - 1]) + 1
            windows.append((start, stop))
        return windows

    def get_component_curves(self, normalized=True, refined=False):
        """The elution (concentration) curve of each XR component, with a stated scale (molass-library#442).

        Use when: you need the elution (concentration) curve of each component on a stated scale, for example the c^2 column of a rank-2 correction.

        ``decomp.xr_ccurves[k].get_xy()[1]`` is the fitted curve on its own scale (its height is the fitted amplitude). The rank-2 (soft-bounded) correction does not use that curve as it is:
        it refines it first, and the refined curve is an *effective* curve for the c^2 model (it can differ from the library curve by several percent and was
        found to loop against it), not the EGH or UV curve. This method returns one or the other, so that a c^2 column or a per-peak analysis uses the curve the correction used.

        Parameters
        ----------
        normalized : bool, optional
            ``True`` (default): every curve scaled to a peak of 1. ``False``: the units of the library curve (the refined curve is multiplied by the peak of the library curve).
        refined : bool, optional
            ``False`` (default): the library curve. ``True``: the refined curve of the rank-2 components (computed by :meth:`get_xr_matrices` when needed); a component
            without a refined curve (rank 1, the ``'bounded'`` method, ``refine_c=False``) keeps its library curve.

        Returns
        -------
        np.ndarray, shape (n_components, n_frames)
            Over the columns of ``xr.M`` (the x of the component curves).
        """
        curves = np.array([np.asarray(c.get_xy()[1], dtype=float) for c in self.xr_ccurves])
        scales = curves.max(axis=1)
        out = curves / scales[:, None]
        if refined and self.rank2_method == 'soft_bounded' and any(r == 2 for r in (self.xr_ranks or [])):
            self.get_xr_matrices()
            for k, info in (self.soft_bounded_info or {}).items():
                if info is not None and info.get('c_refined') is not None:
                    out[k] = np.asarray(info['c_refined'], dtype=float)
        return out * scales[:, None] if not normalized else out

    def get_continuity_report(self, rgcurve=None, shapes=None, **thresholds):
        """Report whether the decomposition describes distinct species or slices of a continuum.

        Combines the plateau structure of the data Rg curve (a single species has a constant Rg,
        a continuum a ramp), the shape heterogeneity of the component Kratky curves and the
        ordering of the components along the elution -- see :mod:`molass.Continuity.Report` and
        :class:`~molass.Continuity.Report.ContinuityReport`. The verdict is one of ``"discrete"``,
        ``"no evidence for distinct species"`` and ``"undetermined"``; it is **never**
        ``"continuum"``, and a missing plateau is weak evidence when the Rg drop is small
        against the noise (see ``power``). The numbers are always reported with the verdict.

        Uses :meth:`get_reliable_rg` (the Rg curve: slow the first time, then cached) and
        :meth:`get_kratky_curves`; the shape library of :meth:`get_kratky_shape_match` is **not** needed.

        Parameters
        ----------
        rgcurve : RgCurve, optional
            The data Rg curve if already at hand (as for ``plot_components(rgcurve=...)``);
            default :meth:`get_rg_curve`.
        shapes : bool or None, optional
            Whether to add the best-matching library shape of each component. ``None`` (default):
            only if :meth:`get_kratky_shape_match` has already been computed, so the report stays
            fast; ``True``: compute it (about 30 s the first time in a session, see
            :func:`molass.Kratky.ShapeMatch.kratky_curves_of`); ``False``: never.
        **thresholds
            Overrides of :data:`molass.Continuity.Report.DEFAULT_THRESHOLDS`, e.g.
            ``excess_min=2.5`` or ``score_min=0.7``.

        Returns
        -------
        molass.Continuity.Report.ContinuityReport

        Examples
        --------
        ::

            report = decomp.get_continuity_report()
            print(report)
            report.verdict, report.power, report.excess
        """
        from molass.Continuity.Report import compute_continuity_report_of
        return compute_continuity_report_of(self, rgcurve=rgcurve, shapes=shapes, **thresholds)

    def get_uv_params(self):
        """Get UV/XR scale ratios (species properties) for all components.

        The ratios ε_i/k represent species-specific properties:
        - ε_i = UV extinction coefficient (chromophore content, protein-specific)
        - k = XR scattering factor (universal, proportional to mass/electron density)

        These ratios are model-independent: they depend only on the molecular
        species, not on the elution model (EGH, SDM, LKM, GRM, EDM).
        During model upgrades with preserve_ratios=True, these values should
        remain constant.

        Returns
        -------
        uv_params : list of float, length n_components
            UV/XR ratio for each component, in the same order as
            ``get_xr_components()`` and ``get_rgs()``.
            These are stored as the ``scale`` attribute of each UvComponentCurve.

        Examples
        --------
        ::

            decomp_egh = corrected.quick_decomposition()
            decomp_lkm = decomp_egh.upgrade(model='LKM')
            
            # Check ratio preservation (unified architecture)
            ratios_egh = decomp_egh.get_uv_params()
            ratios_lkm = decomp_lkm.get_uv_params()
            
            for i, (r1, r2) in enumerate(zip(ratios_egh, ratios_lkm)):
                delta = abs(r1 - r2) / r1 if r1 > 0 else 0
                print(f"Component {i+1}: {r1:.2f} → {r2:.2f} (Δ={delta:.1%})")
        """
        return [uv_cc.scale for uv_cc in self.uv_ccurves]

    def get_rg_curve(self, progress_cb=None, refresh=False):
        """Compute the per-frame Rg curve from the raw XR data.

        Runs a Guinier fit on every elution frame independently and returns
        the results as an ``RgCurve`` object.  This is useful for assessing
        whether a peak is a pure single-component species (flat Rg vs. frame)
        or a heterogeneous mixture (varying Rg).

        Parameters
        ----------
        progress_cb : callable, optional
            Called with intermediate fit progress by the underlying Rg estimator.
        refresh : bool, optional
            Ignore in-memory and disk caches, recompute the curve, and replace the
            disk cache when this decomposition has a cache path.

        .. note::
            This can be slow for large datasets because it fits one Guinier
            region per frame.

        .. note::
            **Thread safety**: unlike :meth:`score`, this touches neither Tk nor matplotlib, so
            it may run on a background thread (molass-gui does) or in a child process
            (:meth:`SecSaxsData.start_rg_curve_process`, which also avoids competing for the GIL
            with a GUI thread).

        Returns
        -------
        rgcurve : molass.Guinier.RgCurve.RgCurve
            An ``RgCurve`` with attributes:

            - ``.x`` — frame indices (integer array)
            - ``.y`` — Rg values in Å; ``NaN`` where Guinier fit failed
            - ``.scores`` — Guinier fit quality scores (0–1)

        Examples
        --------
        ::

            rgcurve = decomp.get_rg_curve()
            import matplotlib.pyplot as plt
            plt.plot(rgcurve.x, rgcurve.y, '.')
            plt.xlabel("Frame")
            plt.ylabel("Rg (Å)")
            plt.title("Rg vs. elution frame")
            plt.show()
        """
        if refresh:
            self._rgcurve = None
        if getattr(self, '_rgcurve', None) is None and not refresh:
            cache_path = getattr(self, '_rg_curve_cache_path', None)
            if cache_path is not None:
                from molass.Guinier.RgCurveCache import load_rg_curve_cache
                self._rgcurve = load_rg_curve_cache(cache_path, self.ssd)
        if getattr(self, '_rgcurve', None) is None:
            parent = getattr(self, '_parent', None)
            if parent is not None:
                # Inherit from parent decomposition — same XR data, no recomputation.
                self._rgcurve = parent.get_rg_curve(progress_cb=progress_cb, refresh=refresh)
            else:
                self._rgcurve = self.ssd.get_rg_curve(progress_cb=progress_cb)
            cache_path = getattr(self, '_rg_curve_cache_path', None)
            if cache_path is not None:
                from molass.Guinier.RgCurveCache import save_rg_curve_cache
                save_rg_curve_cache(cache_path, self.ssd, self._rgcurve)
        return self._rgcurve

    @property
    def has_rg_curve(self):
        """Whether :meth:`get_rg_curve` would return a cached result without computing.

        Mirrors :meth:`get_rg_curve`'s own lookup order (``self._rgcurve`` →
        ``_parent`` chain → ``self.ssd``) without triggering any computation.
        Useful for GUIs/notebooks deciding whether to show a "computing…"
        indicator before calling :meth:`get_rg_curve`.

        Returns
        -------
        bool

        Examples
        --------
        ::

            if not decomp.has_rg_curve:
                show_progress_indicator()
            rgcurve = decomp.get_rg_curve()
        """
        if getattr(self, '_rgcurve', None) is not None:
            return True
        parent = getattr(self, '_parent', None)
        if parent is not None:
            return parent.has_rg_curve
        return getattr(self.ssd, '_rgcurve', None) is not None

    @property
    def estimated_mapping(self):
        """The estimated XR->UV mapping of the data (``ssd.get_mapping()``, a ``MappingInfo``).

        Unlike :attr:`optimized_mapping`, this never reflects an optimization of the UV curves.
        """
        mapping = getattr(self, '_estimated_mapping', None)
        return mapping if mapping is not None else self.ssd.get_mapping()

    @property
    def optimized_mapping(self):
        """The mapping optimized together with the UV component curves, or ``None``.

        A rigorous result (and a decomposition after ``optimize_uv_...``) carries its own
        ``Mapping(a, b)`` in the UV component curves; ``None`` is returned when the UV curves
        use the estimated mapping (e.g. a quick decomposition) or there is no UV.
        """
        estimated = self.estimated_mapping
        for uv_ccurve in (self.uv_ccurves or []):
            mapping = getattr(uv_ccurve, 'mapping', None)
            if mapping is not None:
                if estimated is not None and np.allclose(tuple(mapping), (estimated.slope, estimated.intercept),
                                                         rtol=1e-9, atol=1e-9):
                    return None
                return mapping
        return None

    @property
    def mapping(self):
        """The *estimated* mapping (a ``MappingInfo``), as before.

        For a result whose UV curves use an optimized mapping this is not the mapping the
        result is built on, so a warning is issued: use :attr:`optimized_mapping`,
        :meth:`get_uv_mapping` (whichever applies) or :attr:`estimated_mapping` (explicit).
        """
        optimized = self.optimized_mapping
        if optimized is not None:
            import warnings
            warnings.warn(
                f"Decomposition.mapping is the estimated mapping {tuple(self.estimated_mapping)}, "
                f"but the UV curves of this result use the optimized mapping {tuple(optimized)}. "
                "Use decomp.get_uv_mapping() / decomp.optimized_mapping for the latter, "
                "or decomp.estimated_mapping to silence this warning.",
                UserWarning, stacklevel=2)
        return self.estimated_mapping

    @mapping.setter
    def mapping(self, value):
        self._estimated_mapping = value

    def get_uv_mapping(self):
        """The XR->UV mapping that this decomposition's UV component curves use.

        For a rigorous result this is the *optimized* mapping (``Mapping(a, b)``, also
        :attr:`optimized_mapping`); for a quick decomposition it is the estimated one
        (:attr:`estimated_mapping`). ``None`` without UV.
        """
        optimized = self.optimized_mapping
        if optimized is not None:
            return optimized
        return self.estimated_mapping if self.uv_icurve is not None else None

    def homogeneity(self, **kwargs):
        """Homogeneity analysis of the data with this decomposition's UV->XR mapping.

        Same as :meth:`SecSaxsData.homogeneity` on ``self.ssd`` with ``mapping=self.get_uv_mapping()``
        and this decomposition's Rg curve, so that a rigorous result is analysed with its optimized
        mapping. Use ``molass.Homogeneity.mapping_shift(decomp.ssd.get_mapping(), decomp.get_uv_mapping(), frames)``
        to see how far the optimizer moved the mapping, in XR frames.

        The figure gets the same kind of suptitle as ``plot_components(title='auto')`` --
        ``dataset | model: ... | method: <how this decomposition was made> | mapping: estimated or
        optimized`` -- so that figures of the quick, upgraded and rigorous stages can be told apart;
        pass ``title=`` to replace it (``title=''`` for none).
        """
        kwargs.setdefault('mapping', self.get_uv_mapping())
        kwargs.setdefault('rgcurve', self.get_rg_curve())
        if 'title' not in kwargs:
            from molass.PlotUtils.DecompositionPlot import make_auto_title
            kind = "optimized" if self.optimized_mapping is not None else "estimated"
            kwargs['title'] = f"{make_auto_title(self)} | mapping: {kind}"
        return self.ssd.homogeneity(**kwargs)

    def compute_reconstructed_rgcurve(self, debug=False):
        """Compute the reconstructed Rg curve as a concentration-weighted average.

        At each frame *j*, the reconstructed Rg is the weighted average of
        each component's Rg, weighted by the component's elution intensity::

            Rg_recon(j) = Σ_k  [C_k(j) / Σ_k C_k(j)]  ×  Rg_k

        This matches the legacy ``plot_rg_curves`` / ``compute_rg_curves``
        in ``GuinierTools.RgCurveUtils`` and the ``GuinierDeviation``
        scoring used by ``optimize_rigorously()``.

        Returns
        -------
        rgcurve : molass.Guinier.RgCurve.RgCurve
            An ``RgCurve`` with the same frame indices as the data.
        """
        from molass.Guinier.RgCurve import RgCurve

        # Prefer optimizer's Rg params (from rigorous optimization) over
        # Guinier-fit Rg.  The optimizer's values are directly optimized to
        # match the observed Rg curve and are what MplMonitor displays.
        if self._optimizer_rgs is not None:
            rg_values = self._optimizer_rgs
        else:
            rg_values = self.get_rgs()      # Guinier fit on P vectors
        jv = self.xr.jv

        # Gather component elution curves (n_components arrays)
        cy_list = [c.get_xy()[1] for c in self.xr_ccurves]
        ty = np.sum(cy_list, axis=0)        # total elution curve

        # Concentration-weighted average Rg (matching legacy safe_ratios logic)
        rg_recon = np.zeros_like(ty)
        for rg_k, cy_k in zip(rg_values, cy_list):
            # safe division: where ty is ~0, ratio → 0 (not inf)
            with np.errstate(divide='ignore', invalid='ignore'):
                ratio = np.where(np.abs(ty) > 1e-30, cy_k / ty, 0.0)
            rg_recon += ratio * rg_k

        # Mask low-signal frames as NaN
        with np.errstate(divide='ignore', invalid='ignore'):
            rg_recon = np.where(ty > ty.max() * 1e-3, rg_recon, np.nan)

        scores = np.where(np.isnan(rg_recon), 0.0, 1.0)
        return RgCurve(np.asarray(jv, dtype=int), rg_recon, scores)

    def get_P_at(self, q_target, normalize=False):
        """Return the XR scattering matrix P interpolated onto *q_target*.

        Parameters
        ----------
        q_target : array-like, shape (m,)
            Target q-values in Å⁻¹.
        normalize : bool, optional
            If ``True``, each component column is divided by its maximum so
            that all columns peak at 1.  Default ``False``.

        Returns
        -------
        P_interp : np.ndarray, shape (m, n_components)
            Scattering matrix P evaluated at *q_target*.
        """
        from molass.LowRank.AlignDecompositions import get_P_at
        return get_P_at(self, q_target, normalize=normalize)

    def component_quality_scores(self):
        """
        Compute a per-component reliability score in [0, 1].

        Scores blend Rg distinctiveness (70 %) and area proportion (30 %).
        A score of 0.0 means Guinier fitting failed or Rg is indistinguishable
        from another component's.  A score near 1.0 means the component is
        well-separated in Rg and carries a non-trivial fraction of the signal.

        Returns
        -------
        scores : list of float
            Reliability score for each component, in the same order as
            ``get_rgs()`` and ``get_proportions()``.

        See Also
        --------
        is_component_reliable : threshold-based boolean version.

        Examples
        --------
        ::

            scores = decomp.component_quality_scores()
            for i, s in enumerate(scores):
                print(f"Component {i+1}: reliability = {s:.2f}")
        """
        from molass.LowRank.ComponentReliability import component_quality_scores
        return component_quality_scores(self)

    def is_component_reliable(self, index, threshold=0.5):
        """
        Return ``True`` if component *index* has a quality score ≥ *threshold*.

        Parameters
        ----------
        index : int
            Zero-based component index.
        threshold : float, optional
            Minimum score considered reliable.  Default 0.5.

        Returns
        -------
        bool

        Examples
        --------
        ::

            if not decomp.is_component_reliable(1):
                print("Component 2 may be a noise artifact.")
        """
        from molass.LowRank.ComponentReliability import is_component_reliable
        return is_component_reliable(self, index, threshold=threshold)

    def fit_quality(self):
        """
        How well the component curves fit the XR elution curve, with a verdict (molass-library#427).

        A model upgrade can return a bad fit without failing: the residual is just large
        (e.g. the second peak missed, or a component collapsed to zero). This method makes
        that visible; :meth:`upgrade` warns with it when the verdict is ``'poor'`` or
        ``'failed'``, and :meth:`plot_components` shows the verdict in the ``'auto'`` title
        when it is not ``'ok'``.

        Returns
        -------
        FitQuality
            A ``dict`` (:class:`~molass.LowRank.FitQuality.FitQuality`, one-line ``repr``) with

            - ``rel_residual``: the relative residual of the component curves against the
              XR elution curve;
            - ``source_rel_residual``, ``residual_ratio``: the same for the decomposition
              this one was upgraded from (``source_decomp``, normally the EGH fit) and the
              ratio; ``None`` when this is not an upgrade result;
            - ``height_ratios``: per component, its peak height against the source component
              it replaces (collapsed fits are 0.00-0.03, healthy ones 0.08 and more);
            - ``finite``: whether every component curve is finite;
            - ``verdict``: ``'ok'``, ``'poor'`` (the residual is at least 3 times the source
              fit's and at least 0.15; a provisional rule) or ``'failed'`` (a component curve
              is collapsed or not finite, molass-library#426).

        Examples
        --------
        ::

            edm_decomp = decomposition.upgrade('EDM')
            edm_decomp.fit_quality()
            # fit quality: poor (relative residual 0.244 = 3.39 x the source fit's 0.072; ...)
        """
        from molass.LowRank.FitQuality import fit_quality_impl
        return fit_quality_impl(self)

    def plot_components(self, **kwargs):
        """decomposition.plot_components(title=None, fig=None, axes=None, **kwargs)

        Plot the components.

        Parameters
        ----------
        title : str, optional
            Super title of the plot. Default ``'auto'`` generates one
            identifying the dataset (its folder name), the model and how the
            decomposition was made (quick decomposition, model upgrade, or
            rigorous optimization with its solver), and appends the
            :meth:`fit_quality` verdict when it is not ``'ok'``
            (molass-library#427). Pass a string to use your
            own title, or ``None`` for no title.
        row_labels : bool, optional
            If True, show the leftmost column with the "UV" / "XR" row labels.
            Default is False (column dropped, since the subplot titles already
            say it). Ignored when *axes* are given.
        fig : matplotlib.figure.Figure, optional
            An existing Figure to draw into. If ``None`` (default), a new
            figure is created automatically.
        axes : array-like of shape (2, 3), optional
            A 2×3 array of Axes to draw into. Must be provided together with
            ``fig`` when injecting into an existing subplot grid. If ``None``
            (default), axes are created automatically inside *fig*.

            Expected layout::

                axes[0, 0]  UV elution curves
                axes[0, 1]  UV absorbance curves
                axes[0, 2]  (UV spare / unused)
                axes[1, 0]  XR elution curves
                axes[1, 1]  XR scattering curves (log scale)
                axes[1, 2]  XR Guinier plot  ← Kratky is omitted when axes are injected

            .. note::
                When both *fig* and *axes* are provided the caller is
                responsible for creating axes with compatible geometry.

        rgcurve : molass.Guinier.RgCurve.RgCurve, optional
            If provided, overlays the per-frame Rg values as a scatter plot on
            the XR elution subplot (``axes[1, 0]``), colour-coded by Guinier
            fit score.  Obtain via ``decomp.get_rg_curve()``.

            Example::

                rgcurve = decomp.get_rg_curve()
                decomp.plot_components(rgcurve=rgcurve)

        rg_score_threshold : float, optional
            Only Rg points whose Guinier fit score exceeds this value are
            plotted.  Default is ``None`` (all points shown).
        rg_marker_size : float, optional
            Marker size for the Rg scatter points.  Default is ``12``.
        rg_ylim : tuple of (float, float), optional
            Limits of the Rg axis. By default the upper limit is 2 times the larger of the model Rg and the
            95th percentile of the Rg points with a score of at least 0.5, so that noisy off-peak points do not
            squeeze the curves (molass-library#459).
        rg_cmap : str, optional
            Matplotlib colormap name used to colour Rg markers by score.
            Default is ``'YlGn'``.
        rg_alpha_by_score : bool, optional
            If True, encode the Guinier fit score as marker *alpha* (opacity)
            in addition to colour, so low-score points fade toward transparent
            instead of competing visually with high-confidence ones. Default
            is ``True``.
        rg_alpha_power : float, optional
            Only used when ``rg_alpha_by_score=True``. Alpha is computed as
            ``score ** rg_alpha_power``. Default ``2`` suppresses low/mid
            scores more aggressively than a linear mapping (score 0.3 -> alpha
            0.09) while a perfect score (1.0) always stays fully opaque, since
            ``1 ** power == 1`` for any power.

            Example::

                decomp.plot_components(rgcurve=rgcurve, rg_cmap='YlGn',
                                       rg_alpha_by_score=True, rg_alpha_power=2.5)

        Returns
        -------
        result : PlotResult
            A PlotResult object which contains the following attributes.

            - fig: The matplotlib Figure object.
            - axes: A 2×3 array of Axes objects.
        """
        debug = kwargs.get('debug', False)
        if debug:
            from importlib import reload
            import molass.PlotUtils.DecompositionPlot
            reload(molass.PlotUtils.DecompositionPlot)
        from molass.PlotUtils.DecompositionPlot import plot_components_impl, ALLOWED_KEYS
        for key in kwargs.keys():
            if key not in ALLOWED_KEYS:
                raise ValueError(f"Invalid key: {key}. Allowed keys are: {ALLOWED_KEYS}")
        return plot_components_impl(self, **kwargs)

    def update_xr_ranks(self, ranks, debug=False):
        """
        Update the per-component ranks for the X-ray data.

        Use when: you want to apply rank 2 (the interparticle correction) to components for good.

        The number of components is fixed by the decomposition; this method
        changes their ranks, not their number. The default rank is one per
        component (no interparticle correction). A rank of two requests the
        interparticle correction for that component. The SVD denoising rank
        normally uses the sum of the component ranks; it is not the component
        count or evidence by itself for an interparticle effect.

        This **changes the state** of the decomposition (``xr_ranks`` and the caches derived from it). To compare ranks without that, use :meth:`using_ranks` or
        ``get_xr_matrices(ranks=...)`` (molass-library#441).

        Also invalidates ``guinier_objects``, ``bounded_lrf_info``, and any
        cached Kratky shape-match result (see :meth:`get_kratky_shape_match`), since
        all three are derived from ``get_xr_matrices()``'s output under the
        *previous* ranks. Without this, a prior call to e.g.
        ``get_guinier_objects()`` (made under the old ranks) would leave
        stale, wrong-rank Rg values cached -- and ``get_xr_matrices()``'s
        Bounded LRF path guards on ``self.guinier_objects is None``, so it
        would silently reuse that stale state as its fit seed instead of
        recomputing (molass-library#276).

        .. note::
            This only affects :meth:`get_xr_matrices`/:meth:`get_xr_components`
            and anything built on them (:meth:`plot_components`,
            :meth:`plot_kratky_shape_match`, :meth:`get_kratky_shape_match`). It has
            **no effect** on ``optimize_rigorously()``'s live BH/DE search --
            the rigorous optimizer's own internal engine reconstructs P
            independently and has no awareness of ranks/Bounded LRF at all.
            Calling this *before* ``optimize_rigorously()`` only changes the
            initial seed it's given; calling it on an already-optimized
            result (e.g. from ``load_analysis_session()``) is a pure post-hoc
            diagnostic on that result's elution curves, not a change to any
            optimized parameter.

        Parameters
        ----------
        ranks : list of int
            The ranks for each component. Must have length equal to ``num_components``.

        Returns
        -------
        None

        Raises
        ------
        ValueError
            If the length of ``ranks`` does not match ``num_components``.

        See also
        --------
        recommend_ranks : which components support rank 2 (``rec.ranks`` is the argument).
        using_ranks : try ranks without changing the decomposition.
        """
        if len(ranks) != self.num_components:
            raise ValueError(
                f"Length of ranks ({len(ranks)}) must match num_components ({self.num_components}). "
                f"Expected ranks=[r1, r2, ..., r{self.num_components}] where each ri is the rank for component i."
            )
        self.xr_ranks = ranks
        self.guinier_objects = None
        self.bounded_lrf_info = None
        self.soft_bounded_info = None
        self._soft_bounded_cache = None
        self._kratky_shape_match = None
        self._warn_if_low_q_was_cut(ranks)

    @contextmanager
    def using_ranks(self, ranks):
        """Use ``ranks`` inside a ``with`` block and leave the decomposition exactly as it was afterwards (molass-library#441).

        Use when: you want to compare ranks (rank 1 against rank 2) without changing the decomposition.

        :meth:`update_xr_ranks` changes the state of the decomposition (``xr_ranks`` and the caches derived from it). A diagnostic that compares the rank-1 and the rank-2 profile of a
        component should not: inside the block the ranks are ``ranks``; on exit ``xr_ranks`` (``None`` stays ``None``), ``guinier_objects``, ``bounded_lrf_info``, ``soft_bounded_info``,
        the soft-bounded cache and the Kratky shape-match cache are the objects they were before, also when the block raises.

        Example
        -------
        ::

            with decomp.using_ranks([2, 1]):
                M, C, P, Pe = decomp.get_xr_matrices()
            # decomp.xr_ranks is as before here; get_xr_matrices(ranks=[2, 1]) is the same in one call

        See also
        --------
        update_xr_ranks : changes the ranks for good.
        recommend_ranks : which components support rank 2.
        """
        saved = (self.xr_ranks, self.guinier_objects, self.bounded_lrf_info, self.soft_bounded_info, self._soft_bounded_cache,
                 getattr(self, '_kratky_shape_match', None))
        try:
            self.update_xr_ranks(list(ranks))
            yield self
        finally:
            (self.xr_ranks, self.guinier_objects, self.bounded_lrf_info, self.soft_bounded_info, self._soft_bounded_cache,
             self._kratky_shape_match) = saved

    RANK2_METHODS = ('soft_bounded', 'bounded')

    def set_rank2_method(self, method, **options):
        """
        Choose how the rank-2 (interparticle) components of :meth:`get_xr_matrices` are corrected.

        Use when: you want to choose the method of the rank-2 (interparticle) correction (soft-bounded or bounded).

        Parameters
        ----------
        method : str
            ``'soft_bounded'`` (default): the soft-bounded LRF (:mod:`molass.LowRank.SoftBoundedLrf`): the hard-core envelope used as a soft bound: the plain
            c^2 ratio B/A is multiplied per q by the weight ``tau^2 / (tau^2 + s_r^2)`` (``tau`` the envelope, ``s_r`` the error of B/A), so it is kept where
            the data are sharp and fades out where the noise is larger than the bound (no switch point, no shape model of B(q)); the concentration curve is
            refined first and a whitened SVD denoising is used; the result is in ``soft_bounded_info``. Needs the stated error ``xr.E``. Validated on
            simulations and one real data set; see the module docstring for its limits. The result of this step is cached until the ranks or the method change.
            ``'bounded'``: the earlier Bounded LRF (:mod:`molass.LowRank.BoundedLrf`): B(q) is clipped to the hard-sphere envelope above ``pi/R``; the
            result is in ``bounded_lrf_info``.
        **options
            For ``'soft_bounded'``: ``refine_c`` (default ``True``), ``L`` (default 2.0, the margin of the envelope), ``k_window`` (default ``(0.0, 0.035)``,
            the q range in which K is searched), ``k_rule`` (``'peak'`` default or ``'mean'``, see :func:`molass.LowRank.SoftBoundedLrf.estimate_envelope_K`), ``warn`` (default ``True``).

        Only has an effect for components whose rank is 2 (see :meth:`update_xr_ranks`). Invalidates the cached Guinier objects and diagnostics.

        Examples
        --------
        ::

            decomp = ssd.quick_decomposition(1, ranks=[2])      # the soft-bounded LRF is used for the rank-2 component
            M, C, P, Pe = decomp.get_xr_matrices()
            decomp.soft_bounded_info[0]          # K, cut-off, weights, violation fraction, refined c ...
            decomp.set_rank2_method('bounded')   # the earlier hard clip, for comparison
        """
        if method not in self.RANK2_METHODS:
            raise ValueError(f"unknown rank-2 method {method!r}; use one of {self.RANK2_METHODS}")
        if method == 'bounded' and options:
            raise ValueError("the 'bounded' method has no options")
        allowed = {'refine_c', 'L', 'k_window', 'k_rule', 'warn'}
        bad = set(options) - allowed
        if bad:
            raise ValueError(f"unknown option(s) {sorted(bad)} for 'soft_bounded'; use {sorted(allowed)}")
        self.rank2_method = method
        self.rank2_options = dict(options)
        self._ranks_matrices_cache = {}
        self.guinier_objects = None
        self.bounded_lrf_info = None
        self.soft_bounded_info = None
        self._soft_bounded_cache = None
        self._kratky_shape_match = None

    def rank2_report(self):
        """
        What the rank-2 (interparticle) correction did, per rank-2 component, in one call (molass-library#420).

        Use when: you want to know what the rank-2 (interparticle) correction did to a component and whether rank 2 was justified, after ``update_xr_ranks``.
            Rank 2 increased the Rg and it may be too large (Rg inflation caveat).

        Returns
        -------
        molass.LowRank.Rank2Report.Rank2Report
            A ``dict`` keyed by the component index; its ``repr`` is a short text for a status record. For the soft-bounded LRF each entry has the bound
            (``K``, ``sigma``, ``L``, ``cutoff_q``), the mean weight in the mid-q region and the envelope-violation fraction, the curve refinement
            (``at_bound``, ``max_curve_change`` against the library curve at peak 1), the Rg of the corrected and of the uncorrected (rank 1) profile under
            two Guinier conventions (:func:`molass.Guinier.rg_conventions`) and ``warnings``; for the Bounded LRF the clipped fractions and ``L_penalized``.
            Empty when no component has rank 2. The warnings are the same texts as the ``UserWarning`` of :meth:`get_xr_matrices`, but are not lost when
            ``warn=False`` or when the result is cached; ``findings`` begins with the findings behind these warnings and then adds the ones of the comparison with rank 1. ``K`` is the strength of the best-fitting low-q ratio B/A, **not a detection statistic**: a small K is a warning, a large one is
            not evidence of an effect. Each entry also compares the lower-q Guinier plot with rank 1 (``extensibility``: the departure of ln I below q Rg 0.7 from the line fitted in
            q Rg 0.7-1.2 at rank 1 and corrected, and a ``status``) and its ``findings`` can name ``rank2_adds_bend`` (the correction increases that departure),
            ``lowq_upturn``, ``components_degenerate`` (nearly collinear elution curves) and ``extensibility_unavailable`` (molass-library#435; thresholds provisional).
            ``c_dependence`` (molass-library#476) says whether the lowest q follows the concentration along the peak (``'c-function'``, as a c^2 term does) or the
            time (``'loop'``: the finding ``c_dependence_loop``, another species or a drift); ``rg_against_c`` is the Rg of the frames of the peak binned by
            concentration with its extrapolation to c = 0 (noisy). Limits: a baseline offset above about 5 % passes the test; a minor peak overlapping a neighbour
            is not reliable (:func:`molass.LowRank.CDependence.c_dependence`).

            ``second_direction_not_c2`` (molass-library#487) is the first finding when ``second_direction_report`` of the component's peak window reads ``'not_c2'`` or ``'unclear'``: the extra signal is more
            likely a second species or a composition change than an interparticle effect, and rank 2 then raises the Rg (with a known truth and no c^2 term: +1.4 to +3.0 A). The text gives the Rg with and
            without the correction. ``get_xr_matrices()`` emits one ``UserWarning`` for each of ``second_direction_not_c2``, ``rank2_adds_bend``, ``lowq_upturn`` and
            ``components_degenerate``, once per decomposition and rank vector. ``c_dependence_loop`` is reported here only: it can depend on which lowest q are kept.

        Example
        -------
        ::

            decomp = ssd.quick_decomposition(1, ranks=[2])
            print(decomp.rank2_report())

        See also
        --------
        second_direction_report : is the second direction a c^2 term at all? Takes ``frames=`` from :meth:`get_component_windows` (#438).
        recommend_ranks : the recommended rank of each component.
        get_rg_info : the Guinier window behind the Rg of each component (#488).
        """
        from molass.LowRank.Rank2Report import build_rank2_report
        return build_rank2_report(self)

    def plot_guinier_extensibility(self, component=None, ranks=(1, 2), fig=None):
        """
        Plot the lower-q bend of the Guinier plot of the components at rank 1 and with the rank-2 correction, side by side (molass-library#439).

        The interparticle effect shows as a bend of the Guinier plot at the lowest q; the library's Guinier plot shows only the fitted line over its interval. Here the line is
        fitted in q Rg 0.7-1.2 only (the reference window, shaded; solid) and extended to the lowest q (dashed); the points below q Rg 0.7 are coloured by their departure from it, and
        ``D`` (the mean departure of ln I there; negative: the plot bends down, as for a repulsive effect) and the Rg are annotated. The profile of each panel is that of the
        component alone at that rank (the other components at rank 1), computed with ``get_xr_matrices(ranks=)``, so the decomposition is not changed. The same ``D`` is in the
        ``extensibility`` entry of :meth:`rank2_report`.

        Parameters
        ----------
        component : int or sequence of int, optional
            The components (0-based); default all.
        ranks : sequence of int, optional
            The ranks to show, one column each (default ``(1, 2)``).
        fig : matplotlib.figure.Figure, optional
            The figure to draw in; default a new one.

        Returns
        -------
        PlotResult
            ``fig``, ``axes`` (rows: components, columns: ranks) and ``stats``: ``{component: {rank: {'Rg', 'D'} or None}}`` (``None``: no readable Guinier region).

        Example
        -------
        ::

            result = decomp.plot_guinier_extensibility()
            result.stats[0][1]['D'], result.stats[0][2]['D']      # rank 1 and rank 2 of the first component

        See also
        --------
        rank2_report : the same ``D`` in the ``extensibility`` entry, with the other findings.
        recommend_ranks : which components support rank 2.
        """
        from molass.LowRank.GuinierExtensibility import plot_guinier_extensibility
        return plot_guinier_extensibility(self, component=component, ranks=ranks, fig=fig)

    def recommend_ranks(self, with_r1=True):
        """
        Recommend, per component, whether the interparticle (rank 2) correction is supported (molass-library#434).

        Use when: you ask whether rank 2 (the interparticle correction) is justified for each component.

        The number of components is taken as given; each component gets one of four levels: ``'recommended'`` (a matched filter of the c^2 structure factor fits a
        low-q depression with a physical correlation length), ``'possible'`` (only the Guinier-region rule fires: check for overlap or other artefacts), ``'rank 1'`` and
        ``'undetermined'`` (the Guinier Rg for the size guard is missing). See :mod:`molass.LowRank.RecommendRanks` for the rules, the evidence and the limits.

        Parameters
        ----------
        with_r1 : bool
            Also run the Guinier-region rule (rank 1 against rank 2 of every component, about 5 s per component, cached per rank vector; ``decomp`` is not changed).

        A ``'recommended'`` component whose second direction reads ``'not_c2'`` is capped at ``'possible'`` and left out of ``ranks_with_possible`` (the extra signal is not a c^2 term, molass-library#487);
        when the low-q ratio of the data is below the threshold of the ranks hint, the strongest component gets ``'possible'`` instead of ``'rank 1'`` (a long-range effect).

        Returns
        -------
        molass.LowRank.RecommendRanks.RankRecommendation
            A ``dict`` keyed by the component index; ``.levels``, ``.ranks`` (2 for 'recommended' only, for :meth:`update_xr_ranks`), ``.ranks_with_possible`` (2 for 'recommended' and 'possible', except
            a ``not_c2`` verdict); each entry has the ``verdict`` and ``route`` of the level, ``.info`` has the low-q ratio; its ``repr`` is a short text.

        Example
        -------
        ::

            decomp = ssd.quick_decomposition(1)
            rec = decomp.recommend_ranks()
            print(rec)
            decomp.update_xr_ranks(rec.ranks)

        See also
        --------
        update_xr_ranks : applies the recommended ranks (``rec.ranks``).
        second_direction_report : the evidence for one component; ``frames=decomp.get_component_windows()[k]`` (#438).
        rank2_report : what the rank-2 correction did, once ranks are set.
        SecSaxsData.recommend_decomposition_options : the ranks hint of the whole data, with the low-q ratio behind it in ``opts.info`` (#488); the two can disagree (#487).
        """
        from molass.LowRank.RecommendRanks import recommend_ranks
        return recommend_ranks(self, with_r1=with_r1)

    def composition_change_report(self):
        """Check for composition change that may be mistaken for an interparticle effect.

        Use when: you want an opt-in A-and-B check of the Rg inflation caveat for one elution peak.

        The provisional A-or-B rule compares rise and fall at equal estimated concentration (A) and fits a high-q c^2 term (B).
        A is the absolute mean of signed z-scores of the q < 0.05 to 0.05 <= q < 0.12 intensity ratio; B is the mean squared
        z-score of the c^2 coefficient at max(0.12, 2.9 / Rg) <= q < 0.25 (q in 1/A). The thresholds are A > 1 and B > 2.5.
        It assumes a correct baseline. A wrong baseline can cause false flags; experiment 102 of molass-researcher found false
        flags after baseline correction, while experiment 103 passed on limited complete-peak simulations with a known zero baseline.
        This is not a real-data validation or a baseline-quality check. It does not change rank recommendations or automatic warnings.

        The check uses frames above 5% of the summed-intensity peak and the rank-1 Rg. It supports a one-component decomposition only:
        other component windows have not been validated. B is not applicable when its lower q limit is at least 0.2 1/A.
        A result that is not flagged is not proof of a single species; inspect the matched levels and B's q-window in the report.

        Returns
        -------
        dict
            ``flag`` (also ``report.flag``) is True (suspected), False (not flagged), or None (inconclusive). ``A`` and ``B`` hold their scores, thresholds,
            flags and reasons when unavailable; ``frames`` are column indices of the trimmed matrix and ``rg1`` is the rank-1 Rg.
            When B is not applicable because of particle size, ``flag`` uses A alone.

        Example
        -------
        ::

            print(decomp.composition_change_report())

        See also
        --------
        second_direction_report : the existing second-direction verdict and time-side evidence.
        using_ranks : temporarily compare ranks without changing the decomposition.
        """
        from molass.LowRank.SecondDirection import _composition_change_report
        if self.num_components != 1:
            raise ValueError("composition_change_report currently requires a one-component decomposition")
        if self.xr.E is None:
            raise ValueError("composition_change_report needs the stated error xr.E")
        with self.using_ranks([1]):
            rg1 = self.get_rgs()[0]
        return _composition_change_report(self.xr.qv, self.xr.M, self.xr.E, rg1)

    def second_direction_report(self, frames=None, q_max=None, q_min=None):
        """
        What is the second direction of the X-ray matrix? Evidence for whether it is a pure c^2 term of one species (an interparticle effect) or another time profile
        (a second species, composition drift, aggregation, a baseline error), from the data alone (molass-library#417).

        Use when: you ask whether rank 2 is justified for one component: is its second direction a c^2 term (an interparticle effect) or a second species, drift or a baseline error.
            The check of the Rg inflation caveat: is an Rg that looks too large (inflated) after the correction of interparticle effects real?

        **Rg inflation caveat** (molass-library#496): a correction of interparticle effects that works from the frames of an elution peak (rank 2, or extrapolation such as ALMERGE)
        can take a change in composition under the peak for an interparticle effect, and then report a wrong, usually too large, Rg. A rise of Rg at rank 2 is often correct (real repulsion); a verdict other than ``'c2'`` says it is not confirmed.
        ``'none'`` is not a confirmation either: the second direction is below the noise.

        Both an interparticle effect and two overlapping species give a rank-2 matrix, so SRR, SCD and SNR2 cannot tell them apart; this report reads the structure inside the
        2-dimensional subspace: SNR2 (the gate), a baseline-direction flag, and four time-side indicators (closure, CEF, parity, hysteresis) with provisional reference ranges
        from simulations. It shows the evidence and one plain verdict on top (``report.verdict``: ``'none'``, ``'baseline'``, ``'c2'``, ``'unclear'``, ``'not_c2'``; ``report.headline`` and ``report.meaning`` are its wording, molass-library#424); see :mod:`molass.LowRank.SecondDirection` for the definitions and the limits (a monomer-dimer equilibrium reads like an
        interparticle effect; simulations show that verdicts depend on the frame window and can miss composition changes or flag pure interaction).

        Parameters
        ----------
        frames : (start, stop) or None
            The frames of one component's peak (``start <= frame < stop``), as **column indices of the trimmed matrix** ``decomp.xr.M`` (not the frame numbers of ``xr.jv``,
            which can start at 3). Take them from :meth:`get_component_windows`: ``frames=decomp.get_component_windows()[k]`` (#438, #488). Required when the decomposition has several components (the second direction is defined for one
            species around its peak); ``None`` with one component: the frames above 5 % of the peak.
        q_max : float or None
            The window is ``q < q_max``; ``None``: the default ``0.25`` at which the verdict thresholds were obtained (molass-library#437). Another value is named in the report's notes.
        q_min : float or None
            Optional lower limit of the window (``q >= q_min``).

        Returns
        -------
        molass.LowRank.SecondDirection.SecondDirectionReport
            A ``dict`` whose ``repr`` is a short text.

        Example
        -------
        ::

            decomp = ssd.quick_decomposition(1)
            print(decomp.second_direction_report())

            decomp = ssd.quick_decomposition(2)          # several components: one window each
            for k, window in enumerate(decomp.get_component_windows()):
                print(k, decomp.second_direction_report(frames=window).verdict)

        See also
        --------
        get_component_windows : the ``frames=`` window of each component (column indices, #438).
        recommend_ranks : the recommended rank per component.
        rank2_report : what the rank-2 correction did, once ranks are set.
        """
        from molass.LowRank.SecondDirection import second_direction_report, Q_HI
        xr = self.xr
        if xr.E is None:
            raise ValueError("the second-direction report needs the stated error xr.E, which is missing")
        if frames is None and self.num_components > 1:
            raise ValueError(f"the decomposition has {self.num_components} components: give frames=(start, stop) of one component's peak")
        report = second_direction_report(xr.qv, xr.M, xr.E, frames=frames, q_max=Q_HI if q_max is None else q_max, q_min=q_min)
        report['notes'].append(
            "the rank-2 warning uses the component's half-maximum window; a report on a different window may disagree. "
            "The absence of a warning does not rule out a composition change (molass-library#497)"
        )
        try:
            trunc, n_frames = xr.peak_truncation(), xr.M.shape[1]
            start, stop = report['window']['frames']
            if trunc['truncated_end'] and stop >= n_frames:
                report['notes'].append(trunc.messages[-1] + "; the window reaches the last frame: compare with frames=(start, stop) that stop earlier (molass-library#436)")
            if trunc['truncated_start'] and start <= 0:
                report['notes'].append(trunc.messages[0] + "; the window starts at the first frame (molass-library#436)")
        except Exception:
            pass
        return report

    def _warn_if_low_q_was_cut(self, ranks):
        """Warn when a rank-2 (interparticle) component is requested on data whose lowest-q points were
        cut at the Guinier start: the interparticle effect acts at the lowest q, so the correction then
        has little to act on (molass-library#342)."""
        if not any(int(r) == 2 for r in ranks):
            return
        trimming = getattr(getattr(self, 'ssd', None), 'trimming', None)
        if getattr(trimming, 'small_angle_limit', None) != 'guinier':
            return
        xr_slices = getattr(trimming, 'xr_slices', None)
        n_cut = 0 if xr_slices is None or xr_slices[0] is None else (xr_slices[0].start or 0)
        if n_cut <= 0:
            return
        import warnings
        warnings.warn(
            f"xr_ranks contains a rank-2 component, but the trimming cut the {n_cut} lowest-q points at the "
            f"Guinier start (small_angle_limit='guinier'). The interparticle effect acts at the lowest q, so "
            f"the correction may be hardly visible. Use trimmed_copy(small_angle_limit='extended') (the "
            f"default) or trimmed_copy(xr_qr=(0, stop)) to keep them.",
            UserWarning, stacklevel=3)

    def get_xr_matrices(self, debug=False, ranks=None):
        """
        Get the factorized matrices for the X-ray (SAXS) data.

        Use when: you need the matrices M, C, P and Pe (the scattering profile and elution curve of each component), at the current ranks or at given ranks.

        Parameters
        ----------
        debug : bool, optional
            If True, enable debug mode.
        ranks : list of int, optional
            Compute the matrices for these ranks **without changing the decomposition** (molass-library#441): ``xr_ranks`` and the caches stay as they are
            (see :meth:`using_ranks`). The result is cached per rank vector, rank-2 method and options (a rank-2 profile takes seconds), so a second call with
            the same ranks is immediate; the arrays are copies. ``None`` (default): the ranks of the decomposition.

        Returns
        -------
        XrMatrices : namedtuple ``(M, C, P, Pe)``
            A tuple, so ``M, C, P, Pe = decomp.get_xr_matrices()`` and indexing work, and the fields can be read by name
            (``decomp.get_xr_matrices().P``). **The order is C before P**, the reverse of the ``M ~ P C`` convention: prefer the names.

            M : np.ndarray, shape (n_q, n_frames)
                Measured scattering intensity matrix.
                Rows are q-points; columns are elution frames.
            C : np.ndarray, shape (n_components, n_frames)
                Elution curves (concentration profiles) for each component.
                Each row is one component's elution curve over frames.
            P : np.ndarray, shape (n_q, n_components)
                Scattering profiles (form factors) for each component.
                Each **column** is one component's P(q) in absolute or
                relative intensity units (matching the scale of M).
            Pe : np.ndarray, shape (n_q, n_components)
                Estimated error (standard deviation) on P,
                propagated from the measurement error matrix.

        Notes
        -----
        The q-values corresponding to the n_q rows are stored in
        ``decomp.xr.qv`` (shape ``(n_q,)``, units Å⁻¹); the frame numbers of the
        n_frames columns are stored in ``decomp.xr.jv`` (shape ``(n_frames,)``).

        Example
        -------
        ::

            res = decomp.get_xr_matrices()
            res.P[:, 0]   # scattering profile of component 1
            res.C[0, :]   # elution curve of component 1
            M, C, P, Pe = res   # unpacking works as before (note: C before P)
            q, frames = decomp.xr.qv, decomp.xr.jv

        See also
        --------
        using_ranks : the same for a block of code.
        recommend_ranks : which components support rank 2.
        get_rg_info : the Guinier window behind the Rg of each component profile.
        """
        if ranks is not None:
            key = (tuple(int(r) for r in ranks), self.rank2_method, repr(sorted(self.rank2_options.items())))
            cache = self.__dict__.setdefault('_ranks_matrices_cache', {})
            if key not in cache:
                self._rank2_probe = True                  # a comparison asked for on purpose: no second-direction warning (molass-library#487)
                try:
                    with self.using_ranks(ranks):
                        cache[key] = self.get_xr_matrices(debug=debug)
                finally:
                    self._rank2_probe = False
            return XrMatrices(*(None if a is None else np.array(a) for a in cache[key]))
        if debug:
            from importlib import reload
            import molass.LowRank.LowRankInfo
            reload(molass.LowRank.LowRankInfo)
        from molass.LowRank.LowRankInfo import compute_lowrank_matrices

        xr = self.xr

        # Step 1: naïve factorization (compute_lowrank_matrices unchanged)
        M_, C_, P_, Pe = compute_lowrank_matrices(
            xr.M, self.xr_ccurves, xr.E, self.xr_ranks, debug=debug)

        # Step 2: apply the rank-2 (interparticle) correction if any component is rank-2
        ranks = self.xr_ranks or [1] * self.num_components
        has_rank2 = any(r == 2 for r in ranks)

        if has_rank2:
            if xr.E is None:
                raise ValueError(
                    "a rank-2 (interparticle) component needs the stated error xr.E, which is missing: "
                    "supply the error column with the data, or use rank 1 (update_xr_ranks([1, ...])).")
            from molass.Guinier.RgEstimator import RgEstimator

            # Step 2a: fit seeds from the naïve P. They are always computed here from the
            # naïve P (never taken from cached guinier_objects), so that the result does not
            # depend on call order or on earlier calls (molass-library#294).
            seed_objects = [RgEstimator(np.array([xr.qv, P_[:, i], Pe[:, i]]).T)
                            for i in range(self.num_components)]

            # Step 2b: reconstruct full C and P (including c² rows/B columns)
            cy_list = [c.get_xy()[1] for c in self.xr_ccurves]
            for k, r in enumerate(ranks):
                if r > 1:
                    cy_list.append(cy_list[k] ** r)
            C_full = np.array(cy_list)
            P_full = M_ @ np.linalg.pinv(C_full)

            # Step 2c: apply the chosen rank-2 correction (the soft-bounded LRF by default)
            if self.rank2_method == 'soft_bounded':
                key = (tuple(ranks), repr(sorted(self.rank2_options.items())))
                if self._soft_bounded_cache is not None and self._soft_bounded_cache[0] == key:
                    P_, ep_info = self._soft_bounded_cache[1].copy(), self._soft_bounded_cache[2]
                else:
                    from molass.LowRank.SoftBoundedLrf import apply_soft_bounded_lrf
                    P_, ep_info = apply_soft_bounded_lrf(
                        xr.qv, xr.M, xr.E, C_full, P_full, ranks, seed_objects, **self.rank2_options)
                    self._soft_bounded_cache = (key, P_.copy(), ep_info)
                self.soft_bounded_info = ep_info
                self.bounded_lrf_info = None
            else:
                if debug:
                    from importlib import reload
                    import molass.LowRank.BoundedLrf
                    reload(molass.LowRank.BoundedLrf)
                from molass.LowRank.BoundedLrf import apply_bounded_lrf
                P_, bounded_info = apply_bounded_lrf(
                    xr.qv, P_full, C_full, ranks, seed_objects)
                self.bounded_lrf_info = bounded_info
                self.soft_bounded_info = None

            # Step 2d: re-propagate error for corrected P
            if xr.E is not None:
                from molass.LowRank.ErrorPropagate import compute_propagated_error
                Pe = compute_propagated_error(M_, P_, xr.E)
                # a soft-bounded column has its own, propagated through the estimator that made it (molass-library#448)
                for k, info_k in (self.soft_bounded_info or {}).items():
                    Pe[:, k] = info_k['P_err']

            # Step 2e: cache the Guinier objects of the corrected P (not the seeds)
            self.guinier_objects = [RgEstimator(np.array([xr.qv, P_[:, i], Pe[:, i]]).T)
                                    for i in range(self.num_components)]

            # Step 2f: say when a check of a rank-2 component fails (molass-library#487, #476)
            self._warn_rank2_checks(ranks, P_)

        return XrMatrices(M_, C_, P_, Pe)

    def _rank1_profiles(self):
        """``(P, Pe)`` of the rank-1 (uncorrected) profiles of the current elution curves."""
        from molass.LowRank.LowRankInfo import compute_lowrank_matrices
        xr = self.xr
        _M, _C, P1, Pe1 = compute_lowrank_matrices(xr.M, self.xr_ccurves, xr.E, [1] * self.num_components)
        return P1, Pe1

    def _rank1_rgs(self, profiles=None):
        """The Rg of the rank-1 (uncorrected) profile of each component (``nan`` when the Guinier fit failed)."""
        from molass.Guinier.RgEstimator import RgEstimator
        xr = self.xr
        P1, Pe1 = self._rank1_profiles() if profiles is None else profiles
        rgs = [RgEstimator(np.array([xr.qv, P1[:, k], Pe1[:, k]]).T).Rg for k in range(self.num_components)]
        return [float('nan') if rg is None else float(rg) for rg in rgs]

    def _warn_rank2_checks(self, ranks, P):
        """One ``UserWarning`` per failed check of a rank-2 component (the findings of :meth:`rank2_report` that need the comparison with rank 1 or the peak,
        molass-library#487, #476): ``second_direction_not_c2``, ``rank2_adds_bend``, ``lowq_upturn``, ``components_degenerate``. (``c_dependence_loop`` is in
        ``rank2_report()`` only.)

        Once per decomposition and rank vector; not for ``get_xr_matrices(ranks=...)`` (a comparison asked for on purpose, as in ``recommend_ranks``). An advisory
        report never fails the operation it reports on (a result it cannot read is skipped, molass-library#481).
        """
        if self.__dict__.get('_rank2_probe'):
            return
        key = (tuple(int(r) for r in ranks), self.rank2_method, repr(sorted(self.rank2_options.items())))
        warned = self.__dict__.setdefault('_rank2_verdict_warned', set())
        if key in warned:
            return
        warned.add(key)
        rank2 = [k for k, r in enumerate(ranks) if int(r) == 2]
        messages = []
        try:
            from molass.LowRank.Rank2Report import _second_direction_finding
            profiles = self._rank1_profiles()
            windows, rg_before = self.get_component_windows(), self._rank1_rgs(profiles)
            for k in rank2:
                for found in _second_direction_finding(self, windows[k], rg_before[k], self.guinier_objects[k].Rg):
                    messages.append(f"Rank 2, component {k}: {found.text} See decomposition.rank2_report().")
        except Exception:
            pass
        try:
            from molass.LowRank.Rank2Report import lower_q_extensibility, extensibility_findings, _elution_condition, WARNED_CODES
            P1 = self._rank1_profiles()[0]
            cond = _elution_condition(np.array([np.asarray(c.get_xy()[1], float) for c in self.xr_ccurves]))
            for k in rank2:
                ext = lower_q_extensibility(self.xr.qv, P[:, k], P1[:, k])
                for found in extensibility_findings(ext, cond):
                    if found.code in WARNED_CODES:
                        messages.append(f"Rank 2, component {k}: {found.text}. See decomposition.rank2_report().")
        except Exception:
            pass
        for message in messages:
            warnings.warn(message, UserWarning, stacklevel=3)

    def get_xr_components(self, debug=False):
        """
        Get the per-component objects for the X-ray (SAXS) data.

        Parameters
        ----------
        debug : bool, optional
            If True, enable debug mode.

        Returns
        -------
        components : list of :class:`~molass.LowRank.Component.XrComponent`, length n_components
            One ``XrComponent`` per decomposed component, in component order.

            Each ``XrComponent`` exposes:

            - ``get_guinier_object()`` → Guinier fit result (Rg, I0, fit range)
            - ``get_jcurve_array()`` → ``np.ndarray`` shape ``(n_q, 3)``:
              columns are ``[q, P(q), Pe(q)]`` in Å⁻¹ and intensity units.
            - ``icurve_array`` → ``np.ndarray`` shape ``(2, n_frames)``:
              rows are ``[frame_x, elution_y]``.
            - ``compute_area()`` → scalar, integrated elution area.
        """
        if debug:
            from importlib import reload
            import molass.LowRank.Component
            reload(molass.LowRank.Component)
        from molass.LowRank.Component import XrComponent

        xr_matrices = self.get_xr_matrices(debug=debug)
        xrC, xrP, xrPe = xr_matrices[1:]

        ret_components = []
        for i in range(self.num_components):
            icurve_array = np.array([self.xr_icurve.x, xrC[i,:]])
            jcurve_array = np.array([self.xr.qv, xrP[:,i], xrPe[:,i]]).T
            ccurve = self.xr_ccurves[i]
            ret_components.append(XrComponent(icurve_array, jcurve_array, ccurve))

        return ret_components

    def export_xr_components(self, folder, debug=False):
        """
        Write each XR component's scattering curve to ``<folder>/component_{i+1}.dat``.

        Same format/convention as the tutorial's "How to Export" section
        (``quick_start.ipynb``) and the GUI's "Export Data…" button: a plain
        ``np.savetxt`` of the ``(q, I, error)`` columns from
        :meth:`get_xr_components`'s ``get_jcurve_array()``. Reflects whatever
        ranks are currently set via :meth:`update_xr_ranks` (Bounded LRF
        corrections included), since it reads from :meth:`get_xr_components`.

        Parameters
        ----------
        folder : str
            Destination folder. Created if it doesn't already exist.
        debug : bool, optional
            Passed through to :meth:`get_xr_components`.

        Returns
        -------
        paths : list of str
            The written file paths, one per component, in component order.

        Examples
        --------
        ::

            decomp.export_xr_components(r"C:\\path\\to\\export_folder")
        """
        import os
        os.makedirs(folder, exist_ok=True)

        components = self.get_xr_components(debug=debug)
        paths = []
        for i, comp in enumerate(components):
            path = os.path.join(folder, f"component_{i + 1}.dat")
            np.savetxt(path, comp.get_jcurve_array())
            paths.append(path)
        return paths

    def export(self, folder, fmt='dat', rgcurve=None, compute_rg_curve=False, debug=False):
        """
        Export the decomposition so that its figures can be reproduced, or the
        analysis continued, in other tools (Excel, Origin, IGOR, pandas, ...).

        Writes the following files to ``folder`` (``<ext>`` is ``fmt``):

        - ``component_N.<ext>`` -- XR scattering profile ``(q, intensity, error)``
          of component N (for ``fmt='dat'`` identical to
          :meth:`export_xr_components`, without a header).
        - ``xr_elution.<ext>`` -- ``frame, xr_total, comp1..compN, xr_sum, xr_residual``.
        - ``uv_elution.<ext>`` -- same layout for UV (``uv_total``, ``uv_sum``,
          ``uv_residual``); skipped if there is no UV data.
        - ``uv_spectra.<ext>`` -- ``wavelength, comp1..compN``; skipped if no UV.
        - ``guinier.<ext>`` -- ``component, rg, i0, q_min, q_max, score``
          (NaN where the Guinier fit failed).
        - ``rg_curve.<ext>`` -- per-frame ``frame, rg, score``; see below.
        - ``summary.json`` -- molass version, model, ranks, ``sv``/``fv`` when
          attached (e.g. by ``RunInfo.load_best()``), per-component Rg,
          proportion and UV/XR scale, the file list and anything skipped.

        Column names are ASCII/IGOR-safe (letters, digits and ``_``). ``dat``
        files are whitespace-delimited with a ``# name1 name2 ...`` header line
        (``np.loadtxt`` compatible); ``csv`` files are comma-delimited with a
        plain header row (``pandas.read_csv`` compatible).

        Parameters
        ----------
        folder : str
            Destination folder. Created if it doesn't already exist.
        fmt : {'dat', 'csv'}, optional
            Output format. Default ``'dat'``.
        rgcurve : RgCurve, optional
            The per-frame Rg curve to write. If None, the curve is written only
            if it is already available (see :attr:`has_rg_curve`), because
            computing it is slow.
        compute_rg_curve : bool, optional
            If True and no curve is available, compute it via :meth:`get_rg_curve`.
        debug : bool, optional
            Passed through to the underlying accessors.

        Returns
        -------
        paths : list of str
            The written file paths; ``summary.json`` is last.

        Examples
        --------
        ::

            decomp.export(r"C:\\path\\to\\export_folder", fmt='csv')
        """
        from molass.LowRank.ExportDecomposition import export_decomposition_impl
        return export_decomposition_impl(self, folder, fmt=fmt, rgcurve=rgcurve,
                                         compute_rg_curve=compute_rg_curve, debug=debug)

    def get_scattering_profiles(self, debug=False):
        """
        Get the per-component scattering profiles ``P`` and their errors ``Pe``.

        This is a convenience accessor; equivalent to::

            _, _, P, Pe = decomp.get_xr_matrices()

        Returns
        -------
        qv : np.ndarray, shape (n_q,)
            q-values in Å⁻¹ (alias of ``decomp.xr.qv``).
        P : np.ndarray, shape (n_q, n_components)
            Scattering profiles. ``P[:, i]`` is component ``i``'s profile.
        Pe : np.ndarray, shape (n_q, n_components)
            Propagated standard error on ``P``.

        Notes
        -----
        Use this when you only need the SAXS profiles and want to skip
        constructing :class:`~molass.LowRank.Component.XrComponent` objects.
        For full per-component objects (with Guinier fitting), use
        :meth:`get_xr_components`.
        """
        _M, _C, P, Pe = self.get_xr_matrices(debug=debug)
        return self.xr.qv, P, Pe

    def get_uv_matrices(self, debug=False):
        """
        Get the matrices for the UV data.

        Parameters
        ----------
        debug : bool, optional
            If True, enable debug mode.

        Returns
        -------
        UvMatrices : namedtuple ``(M, C, P, Pe)``
            The matrices for the UV data, as ``XrMatrices`` for the X-ray data (C before P; unpacking and indexing work).
        """
        if debug:
            from importlib import reload
            import molass.LowRank.LowRankInfo
            reload(molass.LowRank.LowRankInfo)
        from molass.LowRank.LowRankInfo import compute_lowrank_matrices

        uv = self.uv
        # the whitened SVD is validated for the X-ray data only (molass-library#418)
        return UvMatrices(*compute_lowrank_matrices(uv.M, self.uv_ccurves, uv.E, self.uv_ranks, whiten=False, debug=debug))

    def get_uv_components(self, debug=False):
        """
        Get the components for the UV data.

        Returns
        -------
        List of UvComponent objects.
        """
        if debug:
            from importlib import reload
            import molass.LowRank.Component
            reload(molass.LowRank.Component)
        from molass.LowRank.Component import UvComponent

        uv_matrices = self.get_uv_matrices(debug=debug)
        uvC, uvP, uvPe = uv_matrices[1:]
        if uvPe is None:
            uvPe = np.zeros_like(uvP)

        ret_components = []
        for i in range(self.num_components):
            uv_elution = np.array([self.uv_icurve.x, uvC[i,:]])
            uv_spectral = np.array([self.uv.wv, uvP[:,i], uvPe[:,i]]).T
            ccurve = self.uv_ccurves[i]
            ret_components.append(UvComponent(uv_elution, uv_spectral, ccurve))

        return ret_components

    def get_pairedranges(self, mapped_curve=None, area_ratio=0.7, concentration_datatype=2, debug=False):
        """
        Get the paired ranges.

        Parameters
        ----------
        mapped_curve : MappedCurve, optional
            If specified, use this mapped curve instead of computing a new one.
        area_ratio : float, optional
            The area ratio for the range computation.
        concentration_datatype : int, optional
            The concentration datatype for the range computation.
        debug : bool, optional
            If True, enable debug mode.

        Returns
        -------
        list of PairedRange
            The list of :class:`~molass.LowRank.PairedRange` objects.
        """
        if self.paired_ranges is None:
            if debug:
                import molass.Reports.ReportRange
                reload(molass.Reports.ReportRange)
            from molass.Reports.ReportRange import make_v1report_ranges_impl
            if mapped_curve is None:
                if self.mapped_curve is None:
                    from molass.Backward.MappedCurve import make_mapped_curve
                    self.mapped_curve = make_mapped_curve(self.ssd, debug=debug)
                mapped_curve = self.mapped_curve
            self.paired_ranges = make_v1report_ranges_impl(self, self.ssd, mapped_curve, area_ratio, concentration_datatype, debug=debug)
        return self.paired_ranges

    def get_r_matrix(self, ranks=None, weighted=False, singular_values='left', include_elution=True):
        """The R matrix of this decomposition, ``P_true = P_svd R``, as one call (molass-library#447).

        Use when: you want to know how ambiguous the decomposition is (the R matrix, the angles between the components).

        ``R`` writes the component profiles in the basis of the leading singular vectors of the data; its singular values, ``|det R|``, the
        angles between the components and the non-negativity window say how ambiguous the decomposition is (for SAMPLE1, Q1, GRM: singular
        values 1.72 / 0.23 / 0.005, components within 17 degrees, a profile stays non-negative within about 19 degrees). See
        :mod:`molass.LowRank.RMatrix` for the result (:class:`~molass.LowRank.RMatrix.RMatrix`: ``R``, polar factors ``S`` and ``Q``,
        ``singular_values``, ``abs_det``, ``angles_deg``, ``outside_span``, ``nonnegativity_window_deg``, ``elution``, ``to_dict()``).

        **Conventions.** The matrix that is decomposed is ``xr.M`` (``weighted=True``: every q row divided by its median error, the whitening
        of the denoising, the profiles likewise); ``singular_values='left'`` (default) puts the singular values into the coefficients
        (``P_svd = U_k``, as in Supplementary Text S1), ``'split'`` splits them evenly (``U_k S_k^(1/2)``, the REGALS convention); the component
        profiles have unit length (R is defined up to a scale per column); the sign of ``u1`` makes the profiles' coordinates positive and
        ``u2``, ``u3`` ... follow the first component, so **only ``abs(det R)`` is meaningful**; ``k`` is the number of components, with the ranks of
        :meth:`get_xr_matrices`.

        Parameters
        ----------
        ranks : list of int, optional
            As in :meth:`get_xr_matrices` (e.g. ``[2]`` for the rank-2 profile of one component).
        weighted : bool, optional
            Decompose the error-weighted matrix (needs ``xr.E``).
        singular_values : {'left', 'split'}, optional
        include_elution : bool, optional
            Also the dual picture for the elution curves (``result.elution``).

        Returns
        -------
        RMatrix

        See also
        --------
        get_xr_matrices : the matrices and the meaning of ``ranks``.
        recommend_ranks : which components support rank 2.
        """
        from molass.LowRank.RMatrix import compute_r_matrix
        matrices = self.get_xr_matrices(ranks=ranks)
        return compute_r_matrix(self.xr.M, matrices.P, C=matrices.C if include_elution else None,
                                E=self.xr.E if weighted else None, weighted=weighted, singular_values=singular_values)

    def get_pr(self, component=None, dmax=None, clean_up=True):
        """The pair distance distribution P(r) of the components (molass-library#200).

        Use when: you need the pair distance distribution P(r) or Dmax of the components.

        Transforms the scattering profile of each component (``get_xr_matrices()`` at the current ranks: ``q``, ``P``, ``Pe``) with the
        indirect Fourier transform of DENSS (``Sasrec``, Shannon channels), the same transform ``estimate_dmax`` runs to find Dmax.

        Parameters
        ----------
        component : int or None
            ``None`` (default): a list with one :class:`~molass.SAXS.PrCurve.PrCurve` per component. An index: that component's curve.
        dmax : float or None
            Use this Dmax instead of estimating it. The estimate takes tens of seconds per profile (about 40 s for 200 points) and can be too
            large for a sharp-edged shape (116 for a sphere of 80); with a Dmax given the transform takes a fraction of a second.
        clean_up : bool
            Let the Dmax estimate clean the data first.

        Returns
        -------
        PrCurve or list of PrCurve
            ``r, P, Perr, dmax = decomp.get_pr(component=0)`` unpacks; the curve also has ``rg`` (from P(r)), ``I0``, ``mwVp``, ``mwVc`` and
            the full ``sasrec``.

        Examples
        --------
        >>> r, P, Perr, dmax = decomp.get_pr(component=0)
        >>> [curve.dmax for curve in decomp.get_pr()]
        """
        from molass.SAXS.PrCurve import compute_pr
        matrices = self.get_xr_matrices()
        q = self.xr.qv
        n = matrices.P.shape[1]
        if component is not None and not 0 <= component < n:
            raise IndexError(f"component {component} is out of range: the decomposition has {n} component(s) (0 ... {n - 1})")
        indices = range(n) if component is None else [component]
        curves = [compute_pr(q, matrices.P[:, k], matrices.Pe[:, k], dmax=dmax, clean_up=clean_up, component=k) for k in indices]
        return curves if component is None else curves[0]

    def get_proportions(self):
        """
        Get the relative area fractions of the XR components.

        Returns
        -------
        proportions : np.ndarray, shape (n_components,)
            Normalised elution-curve area fraction for each component,
            summing to 1.0.  Values are in the range [0, 1].
            Proportional to the amount (concentration × volume) of each
            species in the SEC peak region.
        """
        n = self.get_num_components()
        props = np.zeros(n)
        for i, c in enumerate(self.get_xr_components()):
            props[i] = c.compute_area()
        return props/np.sum(props)

    def get_skewnesses(self):
        """
        Get the skewness of the elution curve of each XR component.

        Defined for every elution model. Negative means a fronting peak, positive a tailing one
        (see :meth:`molass.LowRank.ComponentCurve.ComponentCurve.skewness`).

        Returns
        -------
        skewnesses : list of float
            One value per component, in component order.
        """
        return [c.skewness() for c in self.xr_ccurves]

    def compute_scds(self, debug=False):
        """
        Get the list of SCDs (Score of Concentration Dependence) for the decomposition.

        Returns
        -------
        list of float
            The list of SCD values, one per component. A component of a small area proportion is not evaluated and has ``nan``
            (:func:`molass.Backward.RankEstimator.scd_to_rank` takes it as rank 1).
        """
        if debug:
            import molass.Backward.RankEstimator
            reload(molass.Backward.RankEstimator)
        from molass.Backward.RankEstimator import compute_scds_impl
        return compute_scds_impl(self, debug=debug)
    
    def get_cd_color_info(self):
        """
        Get the color information for the concentration dependence.

        Returns
        -------
        peak_top_xes : list of float
            The list of peak top x values for each component.
        scd_colors : list of str
            The list of colors for each component based on their ranks.
        """
        if self.xr_ranks is None:
            import logging
            logging.warning("Decomposition.get_cd_color_info: xr_ranks is None, using default ranks.")
            ranks = [1] * self.num_components
        else:
            ranks = self.xr_ranks

        peak_top_xes = [ccurve.get_peak_top_x() for ccurve in self.xr_ccurves]
        scd_colors = ['green' if rank == 1 else 'red' for rank in ranks]
        return peak_top_xes, scd_colors
    
    def bound_report(self, fronting_flags=None):
        """The parameters of this XR decomposition that sit on a bound the library sets, and what the data say about it.

        Checks EGH ``tau`` / EDM ``b`` of a component that may not front (``fronting_flags``, default the policy's),
        EDM ``c_inj`` on its floor and the shared ``e`` on the edge of its quick-stage range; for a component that
        may not front it adds the tau/sigma of the data remainder in its window (molass-library#462).

        Returns
        -------
        BoundReport
            Printable; empty (falsy) when nothing is on a bound.
        """
        from molass.LowRank.BoundReport import bound_report
        return bound_report(self, fronting_flags=fronting_flags)

    def upgrade(self, model, *, rgcurve=None, model_params=None, match_curves=False, debug=False, **kwargs):
        """
        Upgrade the decomposition to a physics-aware column model (SDM, EDM, LKM or GRM).

        Use when: you want a physics-aware elution model (EDM, SDM, LKM, GRM) for the components instead of the EGH curves.

        Replaces the EGH elution model with a more physically realistic
        column model. This is a **fresh estimate** of the new model on the same
        data, guided by the EGH decomposition; it does not convert the fit.

        What is carried over: the number of components, the peak positions
        (the means of the components), the Rg values, the ``xr_ranks`` and the
        fronting flags.

        What is not: the fitted widths and shapes of the EGH curves, and everything a
        rigorous optimization has refined (optimized baselines, UV scales, mapping).
        The column parameters of the new model are estimated again from positions,
        widths and Rg. For LKM and GRM only the component scales are then fitted
        (non-negative least squares) and the curves can start quite different from
        the EGH ones (GRM: about twice as broad); SDM and EDM additionally fit their
        parameters to the observed elution curve, not to the EGH curves. Upgrading
        the *rigorous* EGH result therefore gives a start no better than upgrading
        the quick one. Pass ``match_curves=True`` (GRM and LKM) to start near the EGH curves
        instead. ``upgrade()`` does not resume an optimization either: to
        continue from known parameters pass them to
        ``optimize_rigorously(seed_params=...)``.
        ::

            decomp_grm = decomp_egh.upgrade('GRM')
            decomp_grm.score(trimmed_ssd=trimmed)      # the start of a GRM run

        Parameters
        ----------
        model : str
            The name of the column model to use.

            Supported models:

            - ``SDM``: `Stochastic Dispersive Model <https://biosaxs-dev.github.io/molass-essence/stochastic-theory#stochastic-dispersive-model>`_
            - ``EDM``: `Equilibrium Dispersive Model <https://biosaxs-dev.github.io/molass-essence/kinetic-theory#equilibrium-dispersive-model>`_
              (always the constrained/shared-column parameterisation)
            - ``LKM``: `Lumped Kinetic Model <https://biosaxs-dev.github.io/molass-essence/kinetic-theory>`_
            - ``GRM``: General Rate Model (film mass transfer + intraparticle pore diffusion)

        rgcurve : Curve, optional
            The Rg curve to use for the optimization.

        model_params : dict, optional
            The parameters for the model.

        match_curves : bool, optional
            ``True``: after the estimate, fit the parameters of the new components (shared column
            parameters and per-component ones together) by least squares to the component curves of
            *this* decomposition, so that the new model starts near this solution, e.g.
            ``rigorous_egh_result.upgrade('GRM', match_curves=True)``. The result is a start, not a fit of
            the model to the data; ``result.match_curves_info`` has the error (root mean square
            difference to the source curves, relative to the maximum of their sum) before and after.
            Available for ``GRM`` and ``LKM`` (``NotImplementedError`` for the others). Default False.

        pore_dist : str, optional
            For SDM only: pore-size distribution to use.
            ``'mono'`` (default) uses a single pore size (G1200, gamma residence time);
            ``'lognormal'`` uses a lognormal pore distribution (G1300).
            Takes precedence over ``model_params['pore_dist']`` when both are given.

        debug : bool, optional
            If True, reload the modules of the model and show the output the legacy code prints
            (peak-boundary traces, tracebacks of handled exceptions, ...), which is discarded by default.

        **kwargs
            Additional keyword arguments forwarded to the model's
            ``optimize_decomposition`` and downstream estimators
            (e.g. ``poresize_bounds``, ``N0``, ``include_M3`` for SDM —
            see :func:`molass.SEC.Models.SdmEstimator.estimate_sdm_column_params`).

            For ``EDM`` (an unrecognized name is reported with a did-you-mean hint, molass-library#464):
            ``fronting`` (``'auto'``, ``'allow'``, ``'forbid'`` or one bool per component),
            ``tailing_b``, ``refine_per_component``, ``proportions_tolerance`` (share points; the proportions
            prior is on by default when ``proportions`` was given to ``quick_decomposition()``, which records it
            as the analyst's stance, ``self.stance``), ``proportions_weight`` / ``proportions_target`` (explicit
            form of that prior), ``cinj_min``, ``e_bounds``, ``a_bounds``, ``b_bounds``, ``b_max``, ``shared_e``,
            ``position_anchor_scale``, ``suppress_positive_b_warning``; see
            :func:`molass.SEC.Models.EdmOptimizer.optimize_edm_xr_decomposition`. The area shares a result
            actually has are returned by :meth:`get_proportions`; :meth:`bound_report` lists parameters on a bound.

        Returns
        -------
        result : Decomposition
            A new Decomposition object with optimized components.

        Warns
        -----
        UserWarning
            When the new fit is much worse than the decomposition it replaces
            (``fit_quality()`` verdict ``'poor'``: relative residual at least 3 times the
            source fit's and at least 0.15) or collapsed/not finite (``'failed'``), with the
            numbers and the suggestion (another ``num_components`` or other peak positions,
            or stay with the source decomposition). See molass-library#427.
        """
        if debug:
            import molass.SEC.ModelFactory
            reload(molass.SEC.ModelFactory)
        from molass.SEC.ModelFactory import create_model
        if match_curves:
            from molass.SEC.Models.MatchCurves import check_model
            check_model(model)
            kwargs['match_curves'] = True
        sec_model = create_model(model, debug=debug)
        from molass.Global.Quiet import quiet_legacy
        with quiet_legacy(debug):
            new_decomp = sec_model.optimize_decomposition(self, rgcurve=rgcurve,
                                                          model_params=model_params,
                                                          debug=debug, **kwargs)
        from molass.LowRank.FitQuality import warn_if_poor_fit
        if getattr(new_decomp, 'model', None) != 'edm':
            # EDM reports from inside its optimizer (with its proportions prior); the other models report the stance and
            # collapse findings here (molass-library#465)
            from molass.LowRank.Stance import check_upgrade
            try:
                check_upgrade(self, new_decomp, prior_on=False, stacklevel=3)
            except (AttributeError, TypeError, ValueError):
                pass    # the report is advice; a result it cannot read (a stub, a model without curves) must not fail the upgrade
        warn_if_poor_fit(new_decomp)    # UserWarning when the new fit is poor or failed (molass-library#427)
        return new_decomp

    def optimize_with_model(self, model_name, rgcurve=None, model_params=None, debug=False, **kwargs):
        """Deprecated. Use :meth:`upgrade` instead."""
        import warnings
        warnings.warn(
            "optimize_with_model is deprecated; use upgrade() instead.",
            DeprecationWarning,
            stacklevel=2,
        )
        return self.upgrade(model_name, rgcurve=rgcurve, model_params=model_params,
                            debug=debug, **kwargs)

    def recommend_num_components(self, k_max=3, model="SDM", rgcurve=None,
                                 rt_dist="gamma",
                                 cond_threshold=50.0, cos_threshold=0.99,
                                 amp_threshold=0.20, quiet=True, debug=False):
        """
        Recommend ``num_components`` by detecting degeneracy at ``k+1``.

        Sweeps ``k in 1..k_max`` on this decomposition's ``ssd``, runs
        :meth:`upgrade` for each ``k``, and applies a 4-metric
        diagnostic (residual, ``cond(C)``, ``max cos(C[i],C[j])``, amp ratio)
        plus the decision rule from issue #116. See
        :func:`molass.LowRank.NumComponentsRecommender.recommend_num_components`
        for full details.

        Parameters
        ----------
        k_max : int, optional
            Maximum ``num_components`` to try. Default 3.
        model : str, optional
            Model name forwarded to :meth:`upgrade`. Default ``'SDM'``.
        rgcurve : Curve, optional
            Rg curve. If ``None``, computed via ``self.ssd.xr.compute_rgcurve()``.
        rt_dist : str, optional
            SDM residence-time distribution (``'gamma'`` or ``'exponential'``).
        cond_threshold, cos_threshold, amp_threshold : float, optional
            Degeneracy thresholds.
        quiet : bool, optional
            Suppress per-fit stdout/stderr. Default True.
        debug : bool, optional
            If True, do not suppress output and forward downstream.

        Returns
        -------
        Recommendation
            Named tuple ``(recommended_k, reason, metrics)`` where ``metrics``
            is a ``pandas.DataFrame`` with one row per ``k``.

        Examples
        --------
        ::

            rec = decomp.recommend_num_components(k_max=3)
            print(rec.recommended_k, '-', rec.reason)
            print(rec.metrics)
        """
        if debug:
            import molass.LowRank.NumComponentsRecommender as _ncr
            reload(_ncr)
        from molass.LowRank.NumComponentsRecommender import (
            recommend_num_components as _impl)
        return _impl(self, k_max=k_max, model=model, rgcurve=rgcurve,
                     rt_dist=rt_dist,
                     cond_threshold=cond_threshold,
                     cos_threshold=cos_threshold,
                     amp_threshold=amp_threshold,
                     quiet=quiet, debug=debug)

    def make_rigorous_initparams(self, baseparams, debug=False):
        """
        Make initial parameters for rigorous optimization.

        Parameters
        ----------
        debug : bool, optional
            If True, enable debug mode.

        Returns
        -------
        np.ndarray
            The initial parameters for rigorous optimization.
        """
        if self.model == 'egh':
            if debug:
                import molass.Rigorous.RigorousEghParams
                reload(molass.Rigorous.RigorousEghParams)
            from molass.Rigorous.RigorousEghParams import make_rigorous_initparams_impl
            return make_rigorous_initparams_impl(self, baseparams, debug=debug)
        elif self.model == 'sdm':
            if debug:
                import molass.Rigorous.RigorousSdmParams
                reload(molass.Rigorous.RigorousSdmParams)
            from molass.Rigorous.RigorousSdmParams import make_rigorous_initparams_impl
            return make_rigorous_initparams_impl(self, baseparams, debug=debug)
        elif self.model == 'edm':
            if debug:
                import molass.Rigorous.RigorousEdmParams
                reload(molass.Rigorous.RigorousEdmParams)
            from molass.Rigorous.RigorousEdmParams import make_rigorous_initparams_impl
            return make_rigorous_initparams_impl(self, baseparams, debug=debug)
        elif self.model == 'lkm':
            if debug:
                import molass.Rigorous.RigorousLkmParams
                reload(molass.Rigorous.RigorousLkmParams)
            from molass.Rigorous.RigorousLkmParams import make_rigorous_initparams_impl
            return make_rigorous_initparams_impl(self, baseparams, debug=debug)
        elif self.model == 'grm':
            if debug:
                import molass.Rigorous.RigorousGrmParams
                reload(molass.Rigorous.RigorousGrmParams)
            from molass.Rigorous.RigorousGrmParams import make_rigorous_initparams_impl
            return make_rigorous_initparams_impl(self, baseparams, debug=debug)
        else:
            raise ValueError(f"Decomposition.make_rigorous_initparams: Unsupported model '{self.model}'")

    def get_rigorous_param_count(self, debug=False):
        """Return the number of parameters for rigorous optimization.

        Convenience wrapper around :meth:`make_rigorous_initparams` that
        handles the ``baseparams`` setup internally.  Useful for a quick
        sanity-check before committing to a long run::

            decomp_lkm = LKM().optimize_decomposition(decomp_egh)
            print(decomp_lkm.get_rigorous_param_count())  # e.g. 30

        Works for all supported models (EGH, SDM, EDM, LKM).

        Parameters
        ----------
        debug : bool, optional
            If True, show the output the legacy code prints (discarded by default).

        Returns
        -------
        int
            Number of parameters in the flat init-params vector that will be
            passed to the legacy objective function (G1100 / G1200 / G1300 /
            G1400 / G2020).
        """
        return len(self.get_rigorous_initparams(debug=debug))

    def get_rigorous_initparams(self, debug=False):
        """Return the estimator-derived initial parameter vector for rigorous optimization.

        Equivalent to what :meth:`optimize_rigorously` computes internally before
        starting the optimizer.  Useful for seeding one optimizer from the
        decomposition's own estimates (no prior BH/CMA run required)::

            init_params = decomp_sdm.get_rigorous_initparams()
            run_de = decomp_sdm.optimize_rigorously(
                method='DE', seed_params=init_params, ...
            )

        Works for all supported models (EGH, SDM, EDM, LKM, GRM).

        Parameters
        ----------
        debug : bool, optional
            If True, show the output the legacy code prints (peak-boundary traces, tracebacks of
            handled exceptions, ...). It is discarded by default: one call printed ~90 lines.

        Returns
        -------
        np.ndarray
            Flat parameter vector (same shape as ``best_params`` on a completed
            :class:`~molass.Rigorous.RunInfo.RunInfo`).
        """
        from molass.Global.Quiet import quiet_legacy
        from molass.Rigorous.LegacyBridgeUtils import make_basecurves_from_decomposition
        with quiet_legacy(debug):
            _, baseparams = make_basecurves_from_decomposition(self)
            return self.make_rigorous_initparams(baseparams)

    def optimize_rigorously(self, rgcurve=None, analysis_folder=None, method='BH', niter=20,
                            frozen_components=None, free_components=None,
                            frozen_param_groups=None,
                            trimmed_ssd=None,
                            clear_jobs=True, function_code=None,
                            in_process=False, monitor=True, async_=True, progress='dashboard',
                            max_trials=0, debug=False, _dry_run=False,
                            dry_run=False,
                            ns_narrow_bounds=True,
                            ns_adaptive_nsteps=False,
                            ns_nsteps=None,
                            seed_params=None,
                            seed_source=None,
                            constraints=None,
                            pipeline_recipe=None,
                            fronting=None,
                            note=None,
                            num_jobs=1,
                            on_round_start=None,
                            stop_check=None,
                            seed=1234,
                            threads=None,
                            **kwargs):
        """
        Perform a rigorous decomposition.

        Use when: you want to refine the decomposition with the rigorous optimizer (minutes to hours), from the current parameters.

        Parameters
        ----------
        rgcurve : Curve
            The Rg curve to use for the decomposition.
        analysis_folder : str, **required**
            The folder to save analysis results.  Must be provided explicitly —
            passing ``None`` raises ``ValueError``.
            Example: ``analysis_folder='temp_analysis_apo_bh'``.
            Optimization creates the following layout on disk::

                <analysis_folder>/
                    optimized/
                        jobs/
                            000/callback.txt   # job 0
                            001/callback.txt   # job 1 (e.g. after Resume)
                            ...

            Each ``callback.txt`` records per-iteration objective values
            and parameter vectors.  Use ``list_rigorous_jobs()`` to
            inspect existing jobs, or ``load_rigorous_result()`` to
            reconstruct a ``Decomposition`` from a completed job.  To open
            a finished (or running) analysis folder in one call -- best
            result, its SV, jobs, rejected iterations, recipe -- use
            ``molass.load_analysis(analysis_folder)``.

            Settings and logs are kept in ``~/.KekTools/<script name>``, so two
            concurrent runs of one script share them.  Set the environment variable
            ``MOLASS_SETTINGS_NAME`` to a distinct folder name per run (for example
            ``MOLASS_SETTINGS_NAME=job2 python run.py``) to keep them apart; needs
            ``molass-legacy`` with the variable support (molass-library#393).
        method : str, optional
            The optimization algorithm to use. Default is ``'BH'``.

            Valid values:

            - ``'BH'`` — **Basin-Hopping** (default). Nelder-Mead local
              minimization with stochastic perturbation between basins.
              Good general-purpose choice.
            - ``'NS'`` — **Nested Sampling** (UltraNest). Explores the
              full parameter space; useful when the objective landscape
              has multiple well-separated minima.
        niter : int, optional
            Iteration budget.  Meaning depends on ``method``:

            * ``'BH'``: literal number of Basin-Hopping outer steps
              (default 20).
            * ``'NS'``: multiplied by 7 000 to form ``max_ncalls`` for
              UltraNest (``niter=20`` → 140 000 likelihood evaluations).

            Default is 20.
        frozen_components : list of int, optional
            0-based indices of protein components to freeze during optimization.
            Their EGH shape parameters (H, mu, sigma, tau), Rg, and UV scale
            will be held constant at the values from the initial decomposition.
            Mutually exclusive with ``free_components``.
        free_components : list of int, optional
            0-based indices of protein components to optimize. All other
            components will be frozen. This is the complement of
            ``frozen_components`` — use whichever is shorter.
            E.g., ``free_components=[4]`` to optimize only the main peak.
            Mutually exclusive with ``frozen_components``.
        trimmed_ssd : SecSaxsData, optional
            The trimmed but **not** baseline-corrected SSD — i.e., the
            output of ``ssd.trimmed_copy()`` before ``corrected_copy()``.
            When provided, the optimizer fits its model (EGH components +
            linear baseline) directly to this data, while using the
            corrected decomposition for EGH initialization.  This is the
            recommended two-stage approach: baseline correction helps peak
            initialization in the quick stage, but the rigorous stage
            should fit baseline as a free parameter on uncorrected data.

            .. deprecated::
                The old name ``uncorrected_ssd`` is accepted as an alias
                but will be removed in a future release.
        clear_jobs : bool, optional
            If True (default), existing job folders are cleared before starting.
            Set to False after a kernel restart to preserve previous job results
            and reconstruct RunInfo without losing optimization history.
            When False and previous jobs exist, the best params found so far are
            automatically used as ``init_params`` for the new trial (resuming
            from the best known point rather than the original decomp params,
            see issue #169).
        num_jobs : int, optional
            Run ``num_jobs`` full, un-truncated rounds instead of one, each
            round reseeding ``init_params`` from the best params found across
            *all* previous rounds (the same mechanism as calling this method
            repeatedly with ``clear_jobs=(round == 0)``). Default 1 (today's
            single-round behavior, unchanged).

            Requires ``async_=False`` — the call blocks until every round
            completes. Validated monotonic/no-regression on real BH and DE
            runs; see ``molass-researcher/experiments/36_bh_cutomize_trial``.
            Distinct from ``max_trials`` (which is ``monitor=True``-only and
            reseeds from just the previous trial's own best, not the global
            best — see issue #257).
        on_round_start : callable, optional
            Only used when ``num_jobs > 1``. Called as
            ``on_round_start(round_idx, num_jobs, run_info)`` immediately
            after each round's ``run_info`` becomes available (before that
            round blocks) — use it to poll/display progress for the round
            currently in flight, e.g. from a GUI's own polling loop.
        stop_check : callable, optional
            Only used when ``num_jobs > 1``. Called with no arguments before
            each round launches; return a truthy value to abort the remaining
            rounds (the round already in flight is not interrupted by this --
            call ``run_info.stop()`` for that). A stop request written from another process
            (``molass.stop_analysis(folder)``, a file ``optimized/STOP``, #409) is honored at the same
            place; a request left by an earlier run is removed when a call starts.
        seed : int, optional
            The random seed of the optimizer (default 1234, what every run used before the argument
            existed). It is passed to the optimizer subprocess (``seed.txt`` of every job says
            ``seed=...``), recorded as ``optimizer_seed`` in ``recipe.json`` and as ``seed`` in
            ``RUN_MANIFEST.json``, and used by the in-process runner. **Not** the starting vector (that is
            ``seed_params``). The search is deterministic: the same recipe, the same data, the same seed
            and the same library versions give the same trajectory (a run of the GUI's recipe with seed
            1234 followed the GUI run exactly, #408); the later trials of a monitor count up from the seed.
            Results can still differ between machines (#386): the seed does not fix a different BLAS, numpy
            or a float comparison in the quick decomposition that precedes it. With ``num_jobs > 1`` round ``r``
            uses ``seed + r`` (``seed.txt`` of each job says which; ``recipe.json`` keeps ``seed``), so that a round
            that did not improve is not followed by an exact replay of itself (#460); round 0 is unchanged.
        threads : int or None, optional
            Limit the threads of the numerical libraries (``OMP_NUM_THREADS``, ``MKL_NUM_THREADS``,
            ``OPENBLAS_NUM_THREADS``) of the optimizer subprocess. Default ``None``: no limit, the
            subprocess uses every core its BLAS finds, so several runs (or a GUI run next to them) slow
            each other down (#410: 137 -> 201 s per callback); 2 is a sensible value for four parallel
            runs. Applies to ``in_process=False`` only (a warning is given otherwise). The subprocess
            also gets its own settings and log folder under ``~/.KekTools``, named after the analysis folder
            (``MOLASS_SETTINGS_NAME``, unless you set it yourself before the call); both values are in
            ``RUN_MANIFEST.json`` (``threads``, ``settings_name``). The calling process keeps the settings
            folder named after its script: parallel *scripts* of the same name still share that one
            (set ``MOLASS_SETTINGS_NAME`` before ``import molass``).
        in_process : bool, optional
            If False (default), use the recipe-based subprocess path: the optimizer
            runs in a separate OS process, isolating it from crashes and from the
            live-dashboard redraw overhead that competes with the optimizer for
            CPU/lock time during long runs (rigorous optimization is typically a
            long-running, dedicated-experiment operation). ``pipeline_recipe`` is
            auto-constructed when not supplied, making the subprocess reconstruction
            deterministic (avoids the old parent/subprocess divergence, issues
            #117/#119). Set ``True`` to run in this Python process instead --
            useful for short/exploratory runs, or when ``constraints=`` must stay
            active (constraints are not transferred to the recipe subprocess).

            **Subprocess lifecycle** (``in_process=False``, the default):

            * Subprocess is a separate OS process — not killed by kernel interrupt (SIGINT).
            * Kernel restart (SIGTERM): ``atexit`` handler terminates it automatically.
            * Force-kill (SIGKILL): subprocess orphaned; cleaned up on next run.
            * Explicit stop: ``run_info.stop()``.
        monitor : bool, optional
            Controls the ``MplMonitor`` ipywidgets dashboard.  When True
            (default), a live dashboard is shown whether the run is
            in-process or subprocess.  When False, no dashboard is created
            — the run proceeds silently.  Use ``monitor=False`` for batch /
            comparison runs (e.g. ``compare_optimization_paths``) where the
            widget is not needed.
        async_ : bool, optional
            Only meaningful when ``in_process=True``.  If True (default), the optimizer
            runs in a background daemon thread and this call returns a
            :class:`~molass.Rigorous.RunInfo.RunInfo` object **immediately**,
            before the run completes.  Poll :attr:`RunInfo.is_alive` to check
            whether the run is still in progress, then call
            :meth:`RunInfo.wait` (instant if already done) to join the thread
            before accessing results.  Set ``False`` for blocking (batch) runs.
        progress : str or None, optional
            **Deprecated and ignored** — use ``monitor=True``/``False`` instead.
            Kept in the signature only for backward compatibility.
        max_trials : int, optional
            Maximum number of automatic sequential re-trials after each
            trial completes.  Default ``0`` means no automatic re-start —
            the user decides manually via the Resume button.

            Only meaningful when ``in_process=True`` and ``monitor=True``.
            The subprocess path (``in_process=False``) always uses its own
            default of 30.  Set ``max_trials=30`` here to match that
            behaviour for unattended in-process runs.
        debug : bool, optional
            If True, enable debug mode.
        dry_run : bool, optional
            If True, run only the pre-flight checks and return ``None`` before any
            folder, optimizer or subprocess is created: argument validation, the
            idempotency guard, and the warnings about corrected data, constraints
            and ``monitor``. Use it to check a launch path cheaply. Default False.
            ``_dry_run`` is accepted as an alias (backward compatibility).
        seed_params : array-like or None, optional
            Explicit initial parameter vector to use instead of the
            estimator-derived one.  Useful for seeding one optimizer from
            the result of another (e.g. running DE from the BH best)::

                seed = run_bh.best_params
                run_de = decomp.optimize_rigorously(
                    method='DE', niter=5,
                    analysis_folder='temp_de_from_bh',
                    seed_params=seed,
                )

            The length of ``seed_params`` must match the estimator-derived
            vector for the current model and number of components; a mismatch
            raises ``ValueError`` before any folder is made (it used to fall back silently to the
            estimator-derived init, #396).  When ``seed_params`` is provided it takes precedence over
            the ``clear_jobs=False`` resume path. ``recipe.json`` records the seed (``seed_params``) and
            where it came from (``seeded_from``); the first callback entry of job 000 is the objective
            value of the seed (``JobInfo.first_fv``, ``molass.analysis_status(folder).start_fv``).
        seed_source : str or None, optional
            Where ``seed_params`` came from, recorded in ``recipe.json`` as ``seeded_from``, e.g.
            ``"best of analysis-EGH"``. Default ``"seed_params"``.
        fronting : str, sequence of bool or None, optional
            Which components may have a fronting peak in the rigorous stage (EGH ``tau < 0``, EDM
            ``b < 0``). Fronting is rare in SEC and visible in the elution plot, so by default a
            component may front only when its quick EGH fit shows it (``tau / sigma`` below
            ``molass.Rigorous.FrontingPolicy.FRONTING_THRESHOLD``). ``None`` (default): the policy the
            decomposition carries (``decomp.fronting_flags``, set by ``upgrade()``), else ``'auto'``.
            ``'auto'``: detect from the EGH fit; ``'allow'``: every component may front; ``'forbid'``:
            none; or one bool per component. The resolved policy is recorded in ``recipe.json``
            (``fronting``) and shown by ``molass.load_analysis(...).summary()``
            (molass-library#350).
        note : str or None, optional
            Why this analysis exists, e.g. ``"Q2 rank-1 EGH, SAMPLE3"``. Stored in ``recipe.json``
            (``note``) and shown by ``molass.load_analysis(...).summary()`` (molass-library#357). A folder
            that is continued keeps the note recorded earlier unless a new one is given. The name of the
            analysis folder at creation is recorded too (``analysis_folder_name``), so that a later move
            or renaming can be seen.

        Returns
        -------
        RunInfo
            A ``RunInfo`` object that tracks the optimization run.
            For blocking runs (``async_=False``), the run is complete when
            this returns.  For non-blocking runs (``async_=True``), wait for the
            *end* of the run with ``run_info.wait_until_done()`` (``run_info.is_done``
            to poll; same meaning for every kind of run), then ``run_info.load_best()``;
            ``run_info.load_best()`` alone returns as soon as the *first* result exists.

        Notes
        -----
        The elution model (EGH, SDM, EDM) is **not** a parameter of this
        method — it is determined by the decomposition object itself
        (``self.xr_ccurves[0].model``).  Passing ``model=`` raises
        ``TypeError: Unexpected keyword arguments``.

        To upgrade to a different column model, use
        :meth:`upgrade` instead.  That method handles
        EGH → SDM/EDM parameter conversion internally, using the EGH
        shape parameters as a starting point for column-parameter
        estimation.

        Typical staged workflows::

            # EGH → refine with G1100
            decomp = corrected.quick_decomposition()
            run_info = decomp.optimize_rigorously(
                analysis_folder='temp_analysis_apo_egh', ...)
            result_egh = run_info.load_best()

            # EGH → SDM upgrade → refine with G1200/G1300
            run_info_sdm = result_egh.upgrade(
                'SDM', analysis_folder='temp_analysis_apo_sdm', ...)

            # EGH → LKM upgrade → refine with G1400 (auto-detected)
            decomp_lkm = decomp.upgrade('LKM')                 # moment-matching
            run_lkm = decomp_lkm.optimize_rigorously(          # G1400 auto-selected
                analysis_folder='temp_analysis_apo_lkm', ...)

        See Also
        --------
        RunInfo.get_score_breakdown : Inspect the individual score and
            penalty components that make up the objective value (fv).
        RunInfo.is_alive : Check whether an async run is still in progress.
        RunInfo.is_done : ``True`` once the run has finished (all run kinds).
        RunInfo.wait_until_done : Block until the run has finished (all run kinds).
        RunInfo.wait : Block until results are available (behaves differently per run kind).
        RunInfo.load_best : Wait for the first result then load it (recommended
            for ``async_=True`` runs instead of ``wait()`` + ``load_best()``).
        """
        # Backward compatibility: accept old name uncorrected_ssd
        if 'uncorrected_ssd' in kwargs:
            import warnings
            warnings.warn(
                "uncorrected_ssd is deprecated, use trimmed_ssd instead",
                DeprecationWarning, stacklevel=2,
            )
            if trimmed_ssd is not None:
                raise ValueError("Cannot specify both trimmed_ssd and uncorrected_ssd")
            trimmed_ssd = kwargs.pop('uncorrected_ssd')
        # model is auto-detected from decomposition.xr_ccurves[0].model in RigorousImplement.
        # Passing model= explicitly is an error: the decomposition's component curves are
        # authoritative. To use a different column model, call upgrade() first.
        # See: https://github.com/biosaxs-dev/molass-library/issues/230
        if 'model' in kwargs:
            model_val = kwargs.pop('model')
            raise TypeError(
                f"optimize_rigorously() does not accept model={model_val!r}. "
                f"The elution model is determined by the decomposition itself "
                f"(currently '{self.model}'). "
                f"To use a different column model, call "
                f"decomp.upgrade(model={model_val!r}) first, "
                f"then call optimize_rigorously() on the upgraded decomposition."
            )
        # Remaining kwargs are solver-specific hyperparameters (e.g. de_pop_size, de_variant).
        # Pass them through as solver_kwargs without raising TypeError — adding a new solver
        # no longer requires changing this signature (molass-library#204).
        # pipeline_recipe must be extracted before the kwargs catch-all to avoid
        # leaking it into solver_kwargs → set_optimizer_settings → set_setting.
        solver_kwargs = kwargs if kwargs else None
        _dry_run = _dry_run or dry_run
        if frozen_components is not None and free_components is not None:
            raise ValueError("Cannot specify both frozen_components and free_components. Use one or the other.")

        if analysis_folder is None:
            raise ValueError(
                "analysis_folder is required. "
                "Example: optimize_rigorously(analysis_folder='temp_analysis_apo_bh', ...)"
            )

        _VALID_METHODS = {'BH', 'NS', 'MCMC', 'SMC', 'CMA', 'DE', 'NSGA2'}
        if method not in _VALID_METHODS:
            raise ValueError(
                f"Unknown method {method!r}. Valid values: {sorted(_VALID_METHODS)} "
                f"(BH=Basin-Hopping, NS=Nested Sampling, MCMC=Markov Chain Monte Carlo, SMC=Sequential Monte Carlo, CMA=CMA-ES, DE=Differential Evolution, NSGA2=Multi-Objective NSGA-II)"
            )

        # progress is deprecated and ignored; monitor=True/False is the control.

        if free_components is not None:
            n_protein = self.num_components  # protein components (excludes baseline)
            all_indices = set(range(n_protein))
            free_set = set(free_components)
            invalid = free_set - all_indices
            if invalid:
                raise ValueError(f"free_components {sorted(invalid)} out of range [0, {n_protein})")
            frozen_components = sorted(all_indices - free_set)

        import molass.Rigorous.RigorousImplement
        if debug:
            reload(molass.Rigorous.RigorousImplement)
        from molass.Rigorous.RigorousImplement import make_rigorous_decomposition_impl

        if rgcurve is None:
            rgcurve = self.get_rg_curve()  # cached; avoids redundant Guinier fit on repeated calls (#248)

        if not _dry_run:
            from molass.Rigorous.StopRequest import clear_stop_request
            clear_stop_request(analysis_folder)              # a request of an earlier run must not stop this one (#409)

        if num_jobs > 1:
            if async_:
                raise ValueError(
                    "num_jobs > 1 requires async_=False -- each round blocks until it "
                    "completes (and reseeds the next round from its best params) before "
                    "returning. For a non-blocking multi-job sequence, loop over "
                    "optimize_rigorously(clear_jobs=(i == 0), ...) yourself in a background "
                    "thread instead."
                )
            if max_trials:
                import warnings
                warnings.warn(
                    "num_jobs and max_trials both requested -- max_trials's own "
                    "(per-round, monitor=True only) auto-resume would additionally fire "
                    "inside each of the num_jobs rounds. Prefer one or the other.",
                    UserWarning, stacklevel=2,
                )
            run_info = None
            for round_idx in range(num_jobs):
                if stop_check is not None and stop_check():
                    break
                from molass.Rigorous.StopRequest import stop_wanted
                if stop_wanted(analysis_folder):
                    break                                    # molass.stop_analysis(), #409
                # async_=True internally so run_info exists (for on_round_start) before
                # this round's wait() blocks -- the overall call still blocks the caller
                # per the async_=False contract enforced above.
                # the seed starts job 000 only: later rounds continue from the best parameters of all rounds so
                # far (an explicit seed would take priority over that and restart every round from the seed, #396).
                # The optimizer seed of round r is seed + r (#460): a round that did not improve would otherwise be
                # followed by an exact replay (same start, same seed, deterministic search); round 0 is unchanged.
                run_info = make_rigorous_decomposition_impl(self, rgcurve, analysis_folder=analysis_folder, method=method, niter=niter, frozen_components=frozen_components, frozen_param_groups=frozen_param_groups, trimmed_ssd=trimmed_ssd, clear_jobs=(round_idx == 0), function_code=function_code, in_process=in_process, monitor=monitor, async_=True, progress=progress, max_trials=max_trials, debug=debug, _dry_run=_dry_run, ns_narrow_bounds=ns_narrow_bounds, ns_adaptive_nsteps=ns_adaptive_nsteps, ns_nsteps=ns_nsteps, solver_kwargs=solver_kwargs, seed_params=(seed_params if round_idx == 0 else None), constraints=constraints, pipeline_recipe=pipeline_recipe, fronting=fronting, note=note, seed_source=seed_source, seed=(seed if round_idx == 0 else seed + round_idx), threads=threads, _recipe_seed=seed)
                if run_info is None:
                    return None  # _dry_run=True: pre-flight checks done, nothing to run/wait on
                if on_round_start is not None:
                    on_round_start(round_idx, num_jobs, run_info)
                run_info.wait(timeout=0)
            return run_info

        return make_rigorous_decomposition_impl(self, rgcurve, analysis_folder=analysis_folder, method=method, niter=niter, frozen_components=frozen_components, frozen_param_groups=frozen_param_groups, trimmed_ssd=trimmed_ssd, clear_jobs=clear_jobs, function_code=function_code, in_process=in_process, monitor=monitor, async_=async_, progress=progress, max_trials=max_trials, debug=debug, _dry_run=_dry_run, ns_narrow_bounds=ns_narrow_bounds, ns_adaptive_nsteps=ns_adaptive_nsteps, ns_nsteps=ns_nsteps, solver_kwargs=solver_kwargs, seed_params=seed_params, constraints=constraints, pipeline_recipe=pipeline_recipe, fronting=fronting, note=note, seed_source=seed_source, seed=seed, threads=threads)

    def score(self, trimmed_ssd=None, analysis_folder=None,
              function_code=None, debug=False, progress_cb=None, use_stored_params=True):
        """Evaluate the rigorous objective function once at initial parameters.

        A lightweight alternative to :meth:`optimize_rigorously` when you only
        need to know the starting score before launching full BH/NS.  Equivalent
        to the **final plot of the legacy PeakEditor** — UV/XR decompositions
        with individual score components — but callable from a notebook without
        triggering any optimization loop.

        For models other than EGH, call :meth:`upgrade` first::

            decomp_sdm = decomp.upgrade(model='SDM')
            result = decomp_sdm.score(trimmed_ssd=trimmed)

        .. warning::
            **Thread safety**: constructing the optimizer here (and later calling
            :meth:`Score.plot` with ``plot=True``) is **not** safe to call from a
            background thread while an interactive matplotlib backend (e.g.
            ``TkAgg``) is active — it can crash the whole process rather than
            raise a catchable exception. Call ``score()`` from the main thread
            in GUI applications.

        Parameters
        ----------
        trimmed_ssd : SecSaxsData, optional
            Trimmed (uncorrected) SSD (Pattern B, recommended).
        analysis_folder : str, optional
            Where to write optimizer setup artefacts.  Defaults to a
            temporary directory that is deleted after the call.
        function_code : str, optional
            Override auto-detected function code.
        debug : bool, optional
        progress_cb : callable, optional
            Optional progress callback, called at a few natural checkpoints
            during setup: ``progress_cb(phase: str)`` with phase names such as
            ``"Computing Rg curve"``, ``"Building datasets"``,
            ``"Building baseline curves"``, ``"Constructing optimizer"``, and
            ``"Evaluating objective function"``. While the Rg curve is being
            computed (if not already cached), it is instead called once per
            frame as ``progress_cb(rg_buffer, j)`` — the same convention as
            :meth:`get_rg_curve`. Callers distinguish the two by argument count.
        use_stored_params : bool, optional
            For a result loaded from a rigorous job: evaluate the job's optimized parameters (default).
            ``False`` evaluates the parameters derived from the component curves instead (see Notes).
            Ignored for other decompositions.

        Returns
        -------
        Score
            Has ``.sv``, ``.fv``, ``.breakdown``, ``.plot()``,
            ``.diagnose()``, ``.print_summary()``.

        Examples
        --------
        ::

            result_auto = decomp_auto.score(trimmed_ssd=trimmed)
            result_prop = decomp_prop.score(trimmed_ssd=trimmed)
            result_auto.plot(title="Auto EGH")
            result_prop.plot(title="Proportional 1:1:1:1")
            result_auto.print_summary()

        Notes
        -----
        **What is evaluated**: for a decomposition made by :meth:`quick_decomposition` or
        :meth:`upgrade`, the parameters are derived from its component curves (peak
        shapes, Rg values, the mapping of the data, estimated baselines). For a result
        *loaded* from a rigorous job (``load_analysis``, ``load_rigorous_result``,
        ``RunInfo.load_best``), ``score()`` evaluates the optimized parameters of that job
        (baselines, mapping and scales included) on the optimizer of the decomposition the
        run started from, as the run itself did, so ``score().fv`` agrees with
        ``result.fv`` when the same trimmed data are given (``Score.source`` is then
        ``'rigorous'``). Re-deriving them from the optimized curves gives another number
        (fv -1.45 against -1.54 on one analysis): the component curves carry only part of
        the parameters, and the data sets of the optimizer depend on the starting
        decomposition. A result that was changed after loading
        (``upgrade()``) is a different decomposition and is evaluated from its curves.

        **rgcurve**: ``score()`` does not accept ``rgcurve`` as a keyword
        argument.  Pre-compute and cache it by calling
        ``decomp.get_rg_curve()`` *before* ``score()``; the cached value is
        then picked up automatically. Check :attr:`has_rg_curve` beforehand to
        know whether this would happen without triggering computation.
        Without pre-caching, ``score()`` emits a ``UserWarning`` and runs one
        Guinier fit per frame, which is slow.  Example::

            decomp.get_rg_curve()          # caches on decomp
            result = decomp.score(trimmed_ssd=trimmed)

        **Live code reload**: each call rebuilds the legacy optimizer via
        ``import_objective_function()``, which reloads both
        ``molass_legacy.Optimizer.BasicOptimizer`` and the model's
        ``ObjectiveFunctions`` module (e.g. ``G0346``) from disk every time.
        Edits to either file take effect on the *next* call to ``score()`` (or
        ``optimize_rigorously()``) with no kernel restart needed -- but this
        also means ``score()`` is not cheap to call repeatedly just to "poll"
        a value; each call re-imports and re-executes those modules.

        See Also
        --------
        optimize_rigorously : Full BH/NS optimization.
        RunInfo.score : Score at optimized parameters.
        RunInfo.get_score_breakdown : Score breakdown as dict (no visualization).
        """
        from molass.Rigorous.Score import _warn_if_background_thread
        _warn_if_background_thread("Decomposition.score()")

        # A result loaded from a rigorous job: evaluate the job's parameters on the optimizer of the decomposition
        # the run started from (molass-library#394).
        stored_params = getattr(self, '_rigorous_params', None) if use_stored_params else None
        basis = getattr(self, '_rigorous_basis', None)
        target = basis if (stored_params is not None and basis is not None) else self

        if not target.has_rg_curve:
            import warnings
            warnings.warn(
                "Rg curve not pre-computed on this Decomposition. "
                "score() will compute it now (one Guinier fit per frame). "
                "Pre-compute once with: decomp.get_rg_curve()",
                UserWarning, stacklevel=2,
            )
        from molass.Rigorous.Score import make_score_impl
        return make_score_impl(
            target, trimmed_ssd=trimmed_ssd,
            analysis_folder=analysis_folder,
            function_code=function_code, debug=debug,
            progress_cb=progress_cb, params=stored_params,
        )

    def score_initial(self, *args, **kwargs):
        """Deprecated alias for :meth:`score`. Use ``.score()`` instead."""
        import warnings
        warnings.warn(
            "score_initial() is deprecated. Use score() instead.",
            DeprecationWarning, stacklevel=2
        )
        return self.score(*args, **kwargs)

    def load_best_rigorous_result(self, analysis_folder, rgcurve=None, debug=False):
        """Load the best rigorous optimization result from disk.

        .. deprecated::
            Use :func:`molass.Rigorous.RunInfo.restore` instead — it returns a
            ``RunInfo`` handle with the same ``load_best()``/``live_status()``
            interface as a live run, rather than jumping straight to a
            ``Decomposition``.

        Convenience method that combines ``list_rigorous_jobs()`` and
        ``load_rigorous_result()`` into a single call: finds the job
        with the lowest objective function value and reconstructs the
        ``Decomposition`` from it.

        Parameters
        ----------
        analysis_folder : str
            The same ``analysis_folder`` passed to ``optimize_rigorously()``.
        rgcurve : RgCurve, optional
            Pre-computed Rg curve.  Avoids redundant per-frame Guinier
            fitting when loading results.
        debug : bool, optional
            If True, reload modules from disk.

        Returns
        -------
        Decomposition
            A new Decomposition with the best optimized components.

        Raises
        ------
        FileNotFoundError
            If no completed jobs are found.

        See Also
        --------
        RunInfo.get_score_breakdown : Inspect the individual score and
            penalty components that make up the objective value (fv).

        Examples
        --------
        ::

            result = decomp.load_best_rigorous_result("temp_analysis")
            result.plot_components()

            # Fast: skip redundant Guinier fitting by passing rgcurve
            result = decomp.load_best_rigorous_result("temp_analysis", rgcurve=rgcurve)
        """
        import warnings
        warnings.warn(
            "load_best_rigorous_result() is deprecated. Use restore() instead.",
            DeprecationWarning, stacklevel=2
        )
        jobs = self.list_rigorous_jobs(analysis_folder)
        if not jobs:
            raise FileNotFoundError(
                f"No completed jobs found in {analysis_folder}"
            )
        best = min(jobs, key=lambda j: j.best_fv)
        return self.load_rigorous_result(analysis_folder, jobid=best.id, rgcurve=rgcurve, debug=debug)

    def load_rigorous_result(self, analysis_folder, jobid=None, rgcurve=None, debug=False):
        """Load a completed rigorous optimization result from disk.

        This reads saved parameters without launching a new subprocess.
        Use it to view results from a previous session after a kernel or
        VS Code restart.

        .. note::
            Like :meth:`score`, this builds a legacy optimizer: in a GUI application call it from the
            main thread (see the thread-safety warning of :meth:`score`).

        Parameters
        ----------
        analysis_folder : str
            The same ``analysis_folder`` passed to ``optimize_rigorously()``.
            See ``optimize_rigorously()`` for the folder layout.
        jobid : str, optional
            Specific job id (subfolder name, e.g. ``'001'``).  If None,
            loads the latest job.  Use ``list_rigorous_jobs()`` to see
            available jobs.
        rgcurve : RgCurve, optional
            Pre-computed Rg curve.  Avoids redundant per-frame Guinier
            fitting when loading results.
        debug : bool, optional
            If True, reload modules from disk.

        Returns
        -------
        Decomposition
            A new Decomposition with the optimized components.

        Examples
        --------
        After kernel restart, re-run data loading and quick decomposition,
        then::

            result = decomp.load_rigorous_result("temp_analysis_scaffolded", rgcurve=rgcurve)
            result.plot_components(rgcurve=rgcurve)
        """
        if debug:
            import molass.Rigorous.CurrentStateUtils
            reload(molass.Rigorous.CurrentStateUtils)
        from molass.Rigorous.CurrentStateUtils import load_rigorous_result as _load
        return _load(self, analysis_folder, jobid=jobid, rgcurve=rgcurve, debug=debug)

    @staticmethod
    def list_rigorous_jobs(analysis_folder):
        """List completed rigorous optimization jobs on disk.

        Parameters
        ----------
        analysis_folder : str
            The same ``analysis_folder`` passed to ``optimize_rigorously()``.

        Returns
        -------
        list of JobInfo
            Each entry is a ``JobInfo(id, iterations, best_fv, timestamp, n_entries, n_nonfinite, first_fv)``
            namedtuple.  Sorted by job id.

        Examples
        --------
        ::

            jobs = Decomposition.list_rigorous_jobs("temp_analysis_scaffolded")
            for job in jobs:
                print(f"Job {job.id}: {job.iterations} iters, best fv={job.best_fv:.4f}")

            # Then load a specific job
            result = decomp.load_rigorous_result("temp_analysis_scaffolded", jobid=jobs[0].id)
        """
        from molass.Rigorous.CurrentStateUtils import list_rigorous_jobs as _list
        return _list(analysis_folder)

    @staticmethod
    def has_rigorous_results(analysis_folder):
        """Check whether any rigorous optimization results are available.

        Lightweight filesystem check — does not parse results.  Use this
        to poll readiness before calling ``load_rigorous_result()`` or
        ``list_rigorous_jobs()``.

        Parameters
        ----------
        analysis_folder : str
            The same ``analysis_folder`` passed to ``optimize_rigorously()``.

        Returns
        -------
        bool
            ``True`` if at least one job has a ``callback.txt`` file.

        Examples
        --------
        ::

            if Decomposition.has_rigorous_results("temp_analysis"):
                jobs = Decomposition.list_rigorous_jobs("temp_analysis")
        """
        from molass.Rigorous.CurrentStateUtils import has_rigorous_results as _has
        return _has(analysis_folder)

    @staticmethod
    def load_analysis_session(analysis_folder, jobid='best', debug=False, in_folder=None):
        """Reconstruct a full session (ssd, trimmed, decomp, result) from just
        an ``analysis_folder`` -- e.g. to resume a GUI/notebook session after
        a restart, without needing to remember or re-supply the original
        pipeline parameters (read back from the folder's ``recipe.json``).

        Parameters
        ----------
        analysis_folder : str
            Same value passed to ``optimize_rigorously(analysis_folder=...)``.
        jobid : str or None, optional
            Specific job id to load. The default ``'best'`` loads the job with the
            lowest objective value; ``None`` loads the latest valid job.
        debug : bool, optional
            If True, reload modules from disk.
        in_folder : str, optional
            Folder holding the input data, for an analysis folder whose recorded data path
            does not exist here (another machine, moved data).

        Returns
        -------
        ssd, trimmed, decomp, result, recipe
            See :func:`molass.Rigorous.CurrentStateUtils.load_analysis_session`
            for details on each returned value.

        Examples
        --------
        ::

            ssd, trimmed, decomp, result, recipe = Decomposition.load_analysis_session(
                "temp_analysis_scaffolded")
            result.plot_components()
        """
        from molass.Rigorous.CurrentStateUtils import load_analysis_session as _load
        return _load(analysis_folder, jobid=jobid, debug=debug, in_folder=in_folder)

    @staticmethod
    def wait_for_rigorous_results(analysis_folder, timeout=600, poll_interval=5):
        """Block until rigorous optimization results become available.

        Polls the filesystem until at least one job has written a
        ``callback.txt``, or the timeout is reached.

        Parameters
        ----------
        analysis_folder : str
            The same ``analysis_folder`` passed to ``optimize_rigorously()``.
        timeout : float, optional
            Maximum seconds to wait (default 600). Use ``0`` for no limit.
        poll_interval : float, optional
            Seconds between checks (default 5).

        Returns
        -------
        bool
            ``True`` if results appeared, ``False`` if timed out.

        Examples
        --------
        ::

            decomp.optimize_rigorously(analysis_folder="temp", ...)
            if Decomposition.wait_for_rigorous_results("temp"):
                result = decomp.load_rigorous_result("temp")
        """
        from molass.Rigorous.CurrentStateUtils import wait_for_rigorous_results as _wait
        return _wait(analysis_folder, timeout=timeout, poll_interval=poll_interval)

    @staticmethod
    def plot_convergence(analysis_folder, ax=None, title=None):
        """Plot and return convergence data across rigorous optimization jobs.

        Shows two subplots: (1) best fv per job, (2) per-job fv trajectory.
        Returns a ``ConvergenceInfo`` namedtuple for programmatic assessment.

        Parameters
        ----------
        analysis_folder : str
            The same ``analysis_folder`` passed to ``optimize_rigorously()``.
        ax : matplotlib Axes or array of Axes, optional
            If provided, plot into these axes (expects 2).
        title : str, optional
            Figure title.

        Returns
        -------
        ConvergenceInfo
            Namedtuple with fields: ``jobs``, ``best_fv``, ``best_job_id``,
            ``spread``, ``trend`` (``'improving'``/``'worsening'``/``'stable'``),
            ``n_jobs``.

        Examples
        --------
        ::

            info = Decomposition.plot_convergence("temp_analysis")
            print(f"Best: {info.best_fv:.4f}, trend: {info.trend}")
        """
        from molass.Rigorous.CurrentStateUtils import plot_convergence as _plot
        return _plot(analysis_folder, ax=ax, title=title)
