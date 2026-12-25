"""
    LowRank.Findings.py

    What the rank-2 (interparticle) correction found, as data (molass-library#423): per finding a code, the library's own text (the text of the
    ``UserWarning``), a plain-language text without jargon, the part of the profile it affects, a suggested check, and the numbers behind it. The plain texts
    are the words a user of the GUI reads; the thresholds behind the findings are provisional (see ``SoftBoundedLrf``), so a finding is not a risk level.

    The Rg inflation caveat (molass-library#496) is the name of the main thing to check behind a rise of Rg: see ``RG_INFLATION_CAVEAT``.
"""
from dataclasses import dataclass, field

RG_INFLATION_CAVEAT = ("Rg inflation caveat: a correction of interparticle effects that works from the frames of an elution peak (rank 2, or extrapolation such as ALMERGE) "
                       "can take a change in composition under the peak for an interparticle effect, and then report a wrong, usually too large, Rg.")


@dataclass(frozen=True)
class Finding:
    """One thing about a rank-2 correction that deserves a look.

    Attributes
    ----------
    code : str
        ``'refine_at_bound'``, ``'k_small'``, ``'violation'``, ``'q_min_high'`` (soft-bounded LRF); ``'clipped_below_b1'``, ``'clipped_band'``, ``'l_penalized'``,
        ``'kl_negative'``, ``'q_min_high'`` (Bounded LRF); ``'rank2_adds_bend'``, ``'lowq_upturn'``, ``'components_degenerate'``, ``'extensibility_unavailable'``
        (both methods, from the comparison with rank 1 in ``rank2_report()``, molass-library#435); ``'truncated_end'``, ``'truncated_start'`` (the peak is cut by the data
        boundary, molass-library#436); ``'uncertainty_not_informative'`` (the propagated error of the corrected profile is as large as the profile in the Guinier region, or not finite, molass-library#440);
        ``'second_direction_not_c2'`` (the verdict of ``second_direction_report`` for the peak window of a rank-2 component is ``'not_c2'`` or ``'unclear'``: the extra signal is more likely a second species or a composition
        change than an interparticle effect, molass-library#487); ``'c_dependence_loop'`` (the lowest q follows the time, or differs between the rise and the fall of the peak, so it is not a
        function of the concentration as a c^2 term is, molass-library#476).
    text : str
        The library's own text, the one of the ``UserWarning`` (technical).
    plain : str
        One or two sentences in plain language: what it means.
    region : str
        The part of the profile it affects.
    check : str
        A suggested check.
    values : dict
        The numbers behind it.
    """
    code: str
    text: str
    plain: str
    region: str
    check: str
    values: dict = field(default_factory=dict)

    def __str__(self):
        return f"[{self.code}] {self.plain} (affects: {self.region}; check: {self.check})"
