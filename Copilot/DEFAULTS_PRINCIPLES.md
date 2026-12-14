# Principles for defaults and stances in Molass

**Version 0.1 (2026-12-14)** -- first statement; revised by the cycles below. Source of truth for how defaults are decided. A decision about a default cites a clause (P1-P4); a decision that cannot be derived from them is marked **author decides** and is added to the list at the end.

Origin: paper-m, Discussion: "The number of components is the analyst's decision in Molass, and this is deliberate" -- the software gives feedback (score, diagnostics, recommendation), "the final choice stays with the analyst". The same holds for the per-component rank. In the library the species `uv_params` are likewise preserved across `upgrade()`.

## The clauses

**P1 -- Stance.** A choice that states the analyst's scientific position is the analyst's. This covers the number of components, `proportions`, `xr_peakpositions`, ranks, the model family, and an explicit `fronting`. The software never overrides or reinterprets it.

**P2 -- Carry-through.** A stance stated at one step holds at every later step (`upgrade()`, the rigorous stage, a forked analysis) until the analyst changes it. "Holds" is operational: it can be checked on the result (see the measures of the experiments below).

**P3 -- Neutral where silent.** Where the analyst has not chosen, the default is the least committal option that the evidence supports: it adds no structure the data do not show, and the software says what it chose (the recorded policy, `summary()`). "Least committal" is not "most flexible": a freedom that the data cannot identify commits the model to an arbitrary value.

**P4 -- Feedback, not verdict.** When a result contradicts a stance or looks unreliable, the software says so and names the options. It does not repair the result by changing the stance, and it does not stay silent.

## Provenance of a setting

Each setting has a source: `analyst` (given explicitly), `recommended` (proposed by the software, not yet confirmed), `default` (nothing was said). P1 and P2 bind strictly to `analyst`; `recommended` and `default` are hints that P3 and P4 govern. (Status: **not implemented**; whether a confirmed recommendation becomes `analyst` is **author decides**.)

## What a violation is (v0.1)

* **V-share (P2):** with a stated or accepted `proportions`, an upgraded component whose area share is outside 0.5 to 2 times its stated share ("roughly").
* **V-collapse (P2):** a component whose peak height is below 0.2 of the peak height it had before the upgrade.
* **V-silent (P4):** a V-share or V-collapse, or a large loss of fit caused by honoring a stance, with no warning from the library.

## Open (author decides)

* The tolerance of "roughly" (0.5 to 2 times is a first guess), and the weight of the prior that realizes it.
* The evidence threshold of `fronting='auto'` (`FRONTING_THRESHOLD`, -0.05).
* Whether a confirmed recommendation (GUI "OK") becomes a stance.

## Cycle log

| cycle | principle version | cases | violations found | change |
|---|---|---|---|---|
| 1 | 0.1 | experiment 78 (`molass-researcher/experiments/78_default_principles/`) | (to be filled) | (to be filled) |
