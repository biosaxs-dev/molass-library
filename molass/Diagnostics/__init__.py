"""
An object-level menu of the reports that apply to a decomposition or to the data now (molass-library#491).

``decomp.diagnostics()`` and ``ssd.diagnostics()`` list, one line each, the reports that exist for the object in its current state, with the call to make
(arguments filled in for this object), what it tells, a cost note and a status: ``applicable``, ``not applicable (reason)`` or ``already computed (cached)``.
``run=True`` runs the applicable ones and puts their headline verdicts side by side, per component, and names the **disagreements**
(for example a ranks hint of 2 against the verdict ``not_c2`` of the second-direction report). It never changes the object.

The menu is a registry: a report appears in it by one :func:`register` call with a :class:`Diagnostic` (a function that says whether it applies, a function that
gives the call text and, optionally, a function that runs it and returns :class:`Headline` entries). The built-in entries are in :mod:`molass.Diagnostics.Builtin`.
"""
from dataclasses import dataclass, field
from typing import Callable, List, Optional

RUN_NOTE = "run=True runs the applicable reports and can take tens of seconds for several components."


@dataclass
class Headline:
    """One line of what a diagnostic found: ``component`` is the 0-based component or ``None`` for the whole object, ``supports_rank2`` is True / False when the report
    speaks for / against rank 2 (the interparticle correction) of that component and ``None`` when it does not say.

    Use when: the ``run`` function of a report you register returns its headlines.
    """
    text: str
    component: Optional[int] = None
    supports_rank2: Optional[bool] = None


@dataclass
class Diagnostic:
    """One report of the menu.

    Use when: you add a report to the diagnostics menu with ``register``.

    ``applies(obj)`` returns ``None`` when the report applies to the object now and the reason (a sentence) when it does not; ``calls(obj)`` returns the call texts for
    this object; ``run(obj)`` (optional) runs the report and returns a list of :class:`Headline`. ``target`` is ``'decomposition'`` or ``'ssd'``.
    """
    name: str
    target: str
    summary: str
    calls: Callable
    applies: Callable = lambda obj: None
    run: Optional[Callable] = None
    cost: str = ""


_REGISTRY: List[Diagnostic] = []


def register(diagnostic):
    """Add a report to the menu (a new entry of the same ``name`` and ``target`` replaces the old one), and return it.

    Use when: you add a report and want it to appear in ``decomp.diagnostics()`` / ``ssd.diagnostics()`` (and in the disagreement check) without other changes.

    Parameters
    ----------
    diagnostic : Diagnostic
        The entry: name, target, summary, ``calls(obj)``, optional ``applies(obj)`` and ``run(obj)``.
    """
    _REGISTRY[:] = [d for d in _REGISTRY if (d.name, d.target) != (diagnostic.name, diagnostic.target)]
    _REGISTRY.append(diagnostic)
    return diagnostic


def unregister(name, target):
    """Remove a report from the menu (for tests and for replacing a built-in one).

    Use when: you replace a built-in report of the menu or clean up after a test.
    """
    _REGISTRY[:] = [d for d in _REGISTRY if (d.name, d.target) != (name, target)]


def registered(target):
    """The entries of ``target`` (``'decomposition'`` or ``'ssd'``) in registration order.

    Use when: you want to see which reports the menu of a Decomposition or a SecSaxsData is made of.
    """
    _ensure_builtin()
    return [d for d in _REGISTRY if d.target == target]


_builtin_loaded = []


def _ensure_builtin():
    if not _builtin_loaded:
        _builtin_loaded.append(True)
        from molass.Diagnostics import Builtin        # noqa: F401  (registers its entries)


def _target_of(obj):
    if hasattr(obj, 'xr_ccurves'):
        return 'decomposition'
    if hasattr(obj, 'xr'):
        return 'ssd'
    raise TypeError(f"diagnostics() takes a Decomposition or a SecSaxsData, not {type(obj).__name__}")


def _state_key(obj, target):
    if target == 'decomposition':
        ranks = getattr(obj, 'xr_ranks', None) or [1] * obj.num_components
        return (tuple(int(r) for r in ranks), getattr(obj, 'rank2_method', None))
    return ((), None)


@dataclass
class DiagnosticsMenu:
    """The result of :func:`diagnostics`: ``rows`` (one dict per report: ``name``, ``status``, ``reason``, ``calls``, ``summary``, ``cost``), ``headlines`` (``{name: [Headline]}``,
    empty without ``run``) and ``disagreements`` (sentences); ``print()`` / ``repr`` is the text.

    Use when: you want to read the result of ``diagnostics()`` (rows, headlines, disagreements) in code.
    """
    label: str
    target: str
    rows: List[dict]
    headlines: dict = field(default_factory=dict)
    disagreements: List[str] = field(default_factory=list)
    ran: bool = False

    def __repr__(self):
        lines = [f"Diagnostics of this {self.label} (molass-library#491): the reports that apply now, with the call to make"]
        for row in self.rows:
            status = row['status'] if row['reason'] is None else f"not applicable: {row['reason']}"
            lines.append(f"  [{status}] {row['name']}: {row['summary']}" + (f" ({row['cost']})" if row['cost'] else ""))
            if row['reason'] is None:
                lines.extend(f"      {call}" for call in row['calls'])
        if self.ran:
            lines.append("Headlines (run=True):")
            for name, heads in self.headlines.items():
                for h in heads:
                    where = "" if h.component is None else f"component {h.component}: "
                    lines.append(f"  {name}: {where}{h.text}")
                if not heads:
                    lines.append(f"  {name}: nothing to report")
            lines.append("Disagreements:" if self.disagreements else "No disagreement between the reports that ran.")
            lines.extend(f"  {d}" for d in self.disagreements)
        else:
            lines.append(RUN_NOTE)
        return "\n".join(lines)

    __str__ = __repr__


def _find_disagreements(headlines, n_components):
    """Per component, the reports that speak for rank 2 against the reports that speak against it."""
    def say(pairs):
        return "; ".join(f"{name} ({h.text})" for name, h in pairs)

    out = []
    for k in range(n_components):
        votes = [(name, h) for name, heads in headlines.items() for h in heads
                 if h.supports_rank2 is not None and h.component in (k, None)]
        pro = [(n, h) for n, h in votes if h.supports_rank2]
        con = [(n, h) for n, h in votes if not h.supports_rank2]
        if pro and con:
            out.append(f"component {k}: for rank 2: {say(pro)}; against: {say(con)}")
    return out


def diagnostics(obj, run=False):
    """The menu of the reports that apply to ``obj`` (a ``Decomposition`` or a ``SecSaxsData``) now; see the module docstring.

    Use when: you do not know which of the several reports (second direction, recommended ranks, rank-2 report, ranks hint, ...) answers your question or applies now, and whether they agree.

    Parameters
    ----------
    obj : Decomposition or SecSaxsData
    run : bool, optional
        Run the applicable reports and show their headlines side by side with the disagreements (can take tens of seconds). A report that raises is shown as failed, never raised.

    Returns
    -------
    DiagnosticsMenu
        Does not change ``obj``. The headlines of a run are kept per object and per ranks, so a second call shows ``already computed (cached)``.
    """
    target = _target_of(obj)
    cache = obj.__dict__.setdefault('_diagnostics_cache', {})
    state = _state_key(obj, target)
    rows, headlines = [], {}
    for d in registered(target):
        try:
            reason = d.applies(obj)
        except Exception as exc:                                  # a menu entry never makes the menu fail
            reason = f"could not be checked ({type(exc).__name__}: {exc})"
        calls = []
        if reason is None:
            try:
                calls = list(d.calls(obj))
            except Exception as exc:
                reason = f"could not be formed ({type(exc).__name__}: {exc})"
        row = dict(name=d.name, status='already computed (cached)' if reason is None and (d.name, state) in cache else 'applicable',
                   reason=reason, calls=calls, summary=d.summary, cost=d.cost)
        rows.append(row)
        if run and reason is None and d.run is not None:
            if (d.name, state) not in cache:
                try:
                    cache[(d.name, state)] = list(d.run(obj))
                except Exception as exc:
                    row['status'] = f"failed: {type(exc).__name__}: {exc}"
                    continue
            headlines[d.name] = cache[(d.name, state)]
    n = obj.num_components if target == 'decomposition' else 0
    label = f"Decomposition ({n} component{'s' if n != 1 else ''}, ranks {list(state[0])})" if target == 'decomposition' else "SecSaxsData"
    return DiagnosticsMenu(label, target, rows, headlines, _find_disagreements(headlines, n) if run else [], ran=run)
