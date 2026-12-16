# Principles for defaults and stances in Molass

**Version 0.3 (2026-12-14)** -- revised after cycle 2 (the cost of a stance is measured against the fit without it, P4 (b)); earlier: after cycle 1 (see the cycle log). Source of truth for how defaults are decided. A decision about a default cites a clause (P1-P4); a decision that cannot be derived from them is marked **author decides** and is added to the list at the end.

Origin: paper-m, Discussion: "The number of components is the analyst's decision in Molass, and this is deliberate" -- the software gives feedback (score, diagnostics, recommendation), "the final choice stays with the analyst". The same holds for the per-component rank. In the library the species `uv_params` are likewise preserved across `upgrade()`.

## The clauses

**P1 -- Stance.** A choice that states the analyst's scientific position is the analyst's. This covers the number of components, `proportions`, `xr_peakpositions`, ranks, the model family, and an explicit `fronting`. The software never overrides or reinterprets it.

**P2 -- Carry-through.** A stance stated at one step holds at every later step (`upgrade()`, the rigorous stage, a forked analysis) until the analyst changes it. "Holds" is operational: it can be checked on the result (see the measures of the experiments below).

**P3 -- Neutral where silent.** Where the analyst has not chosen, the default is the least committal option that the evidence supports: it adds no structure the data do not show, and the software says what it chose (the recorded policy, `summary()`). "Least committal" is not "most flexible": a freedom that the data cannot identify commits the model to an arbitrary value.

**P4 -- Feedback, not verdict.** When a result contradicts a stance or looks unreliable, the software says so and names the options. It does not repair the result by changing the stance, and it does not stay silent. Two cases are named explicitly (v0.2): **(a)** a stance the model cannot carry (a component that vanishes however strongly the stance is asked for) is reported with the component, its stated and its resulting share, and the options (fewer components, another model); this is information about the model, not a reason to change the stance. **(b)** Honoring a stance that costs fit says so, with the size of the cost **relative to the fit without the stance** (not relative to the source fit: cycle 2 showed that the free fit often beats the source, so that proxy misses 44 % of the costly cases), and names the shares the free fit would give. **(c) (2026-12-16, molass-library#482)** A warning is only feedback if it is read: before a new warning ships, its fire rate is measured on the inventory sets (molass-researcher experiment 68, 248 sets) and recorded with it. The first start-outside-bounds warning would have fired on 66-73 % of the sets (experiment 93); restricted to a violation of more than 1 % of the width of the bounds and without the EGH model parameters it fires on 35-41 %.

## Provenance of a setting

Each setting has a source: `analyst` (given explicitly), `recommended` (proposed by the software, not yet confirmed), `default` (nothing was said). P1 and P2 bind strictly to `analyst`; `recommended` and `default` are hints that P3 and P4 govern.

**Required (v0.2):** the library records a stated `proportions`, `num_components` and `xr_peakpositions` on the decomposition with their source, so that `upgrade()` and the rigorous stage can carry them (P2) and report on them (P4). Without the record the library cannot tell a stance from a default; cycle 1 had to inject the stance by hand. An analyst-stated `proportions` turns the proportions prior of `upgrade('edm')` on by default (the weight is **author decides**); a `recommended` or `default` proportions never does. Status: **not implemented** (cycle 2). Whether a confirmed recommendation becomes `analyst` is **author decides**.

## What a violation is (v0.2)

* **V-share (P2):** with a stated or accepted `proportions`, an upgraded component whose area share is outside 0.5 to 2 times its stated share ("roughly"). (Cycle 1: an absolute floor of 0.03 would excuse only 2 of 21 remaining cases, so the relative rule stays.)
* **V-collapse (P2):** a component whose peak height is below 0.2 of the peak height it had before the upgrade.
* **V-silent (P4):** a V-share or V-collapse, or a loss of fit above 1.2 times caused by honoring a stance, with no warning from the library that names it (the "b > 0" warning does not count).
* **V-unhonorable (P4, new):** a violation that stays at the strongest weight tried (a component that vanished at weight 10): reported as a model limit, not counted against the mechanism, but it must not be silent.

## Open (author decides)

* The weight of the prior that realizes "roughly" (1 repairs 48 of 68 violations at the cost of 12.5 % of the cases above 1.2 x in residual; 10 repairs 53 at 17.7 %). Under discussion 2026-12-14: state it as a tolerance in share points instead of a bare weight.
* The evidence threshold of `fronting='auto'` (`FRONTING_THRESHOLD`, -0.05).

## Decided (author, 2026-12-14)

* **A stance that the model cannot carry is warned about, not stopped** (P4 (a)).
* **An accepted recommendation belongs to the stance** (P1): a value that reaches `quick_decomposition(...)` explicitly, including one copied from a recommendation, is `analyst`. Whether a bare `recommend_decomposition()` (the software decides and applies at once) counts as accepted is **to be confirmed**.

## Cycle log

| cycle | principle version | cases | violations found | change |
|---|---|---|---|---|
| 1 | 0.1 -> 0.2 | experiment 78: 248 sets with their default shares as the stated stance + OAGI with explicit `[8.0, 0.7, 1.3]`; `upgrade('edm')` as it is and with the prior (weights 1 and 10) | today: V-share 27.4 %, V-collapse 10.9 %, 76 % of the violations silent; with the prior (w1): V-share 8.5 %, V-collapse 3.6 %, 62 % silent, 12.5 % of the cases lose more than 20 % of the fit, nearly all silently; 9 components vanish even at weight 10 | provenance made required; P4 (a) and (b) named; V-unhonorable added; the code is cycle 2 |
| 2 | 0.2 -> 0.3 | experiment 78, cycle 2: the same 248 sets, stance recorded by the library and the prior on by default (tolerance 0.03), warnings; OAGI explicit; a swapped stance | V-share 5.2 % (today 26.6 %), V-collapse 2.8 %, every violation named; but 20 % of the cases lose more than 20 % of the fit to the stance, and the proxy (residual against the source fit) catches only 56 % of them | cost measured against the free fit, with the free fit's shares named (cycle 3) |
