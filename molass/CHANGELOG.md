# molass changelog

Newest first. This file ships inside the installed package, next to `CONTEXT.md`
(`os.path.join(os.path.dirname(molass.__file__), "CHANGELOG.md")`), so it describes the version you
have, or the next ones if you upgrade. The same text is the body of each GitHub Release.

Each version has the same headings: **Changed (behavior)** (what can make existing code or results
differ; read this first), **Added**, **Fixed**, **Requires**. Issue numbers are of
`biosaxs-dev/molass-library` unless written out.

Detect a feature instead of comparing versions: `hasattr(molass, "fork_analysis")`, or
`molass.requires("1.4.0")` (raises `ImportError` when older). Versions before 1.2.2: see the GitHub Releases.

## 1.6.0 (2026-12-25)

Headline: the opt-in composition-change report and Rg inflation caveat, propagated rank-2 errors, richer diagnostics, and more reliable subprocess status.

### Changed (behavior)
- **`Pe` of the soft-bounded (rank-2) profiles is propagated through the estimator** (#448): it was 2-4 times too large at mid and high q and up to 4 times too small at low q in simulations; now the scatter over noise draws is 1.0-1.35 times `Pe`. The Guinier Rg does not change.
- **`get_xr_matrices()` also warns about `rank2_adds_bend`, `lowq_upturn` and `components_degenerate`** of a rank-2 component (#476).

### Added
- **Opt-in composition change report**: `decomp.composition_change_report()` reports provisional indicators A and B for one component. It does not change automatic warnings or ranks. The combined rule passed the tested complete-peak simulations with a known zero baseline; corrected-data tests produced false alarms, so a real-data result is not proof of composition.
- **The Rg inflation caveat** (#496): a correction of interparticle effects that works from the frames of an elution peak can take a change in composition under the peak for an interparticle effect and report a wrong, usually too large, Rg. The `second_direction_not_c2` finding and warning now carry the name; `plot_components()` shows the rank-1 Rg beside the rank-2 Rg in the Guinier legend; `AnalysisInfo.diagnose()` reports the finding for rank-2 components; `molass.api.find("Rg inflation")` / `find("Rg too large")` lead to the checks.
- **`rank2_report()`: does the lowest q follow the concentration** (`c_dependence`, finding `c_dependence_loop`), and the Rg of the peak's frames against concentration (`rg_against_c`) (#476).
- **Known truth on the geometry of a real data set** (#489): `simulate_ssd(like=, interaction=, xr_error_model="like")`, `Interaction`, `Species.from_curve`, `truth_curves`, `Decomposition.with_ccurves`, `TabulatedCurve`, `ErrorModel.calibrate_scale`.
- **A ghost component of a rigorous result is flagged** (implausible Rg or an apex at the data edge): `AnalysisInfo.diagnose()`, `decomp.diagnostics()`, and area shares in `print(info)` (#494).
- **`rigorous_bound_report()`** names the parameters of SDM, LKM and GRM and takes `min_violation=` (#478).
- **`version_info()` names the BLAS CPU kernel**, the cause of results that differ between machines (#386).

### Fixed
- A nonzero optimizer subprocess return code is recorded as `failed`, not `completed`, and appears in analysis diagnostics (#493). A stop is not yet distinguished reliably from a failure; the requested job count is not yet recorded.
- Second-direction reports and rank-2 warnings identify their different frame windows; either verdict can miss a composition change or misread an interaction (#497). Thresholds and default windows are unchanged.

### Requires
- `molass_legacy>=1.7.7`.

## 1.5.0 (2026-12-22)

Headline: the rank-2 guidance (`recommend_ranks()` and the rank-2 report know when the second direction is not a c^2 term, so OAGI_INTERPARTICLE is recommended [2, 1], not [2, 2]), the Guinier window and the rank-1 Rg beside the rank-2 Rg, the task index `molass.api.find`, `decomp.diagnostics()`, and the `c_inj` start of the EDM rigorous optimizer no longer clipped.

### Changed (behavior)
- **`recommend_ranks()` takes the second-direction verdict and the low-q ratio into account** (#487, items 2 and 3 of the issue; molass-researcher experiment 95). (1) Every entry has the `verdict` and `snr2` of `second_direction_report` for the peak window of the component and the `route` that gave its level; a `'recommended'` component whose verdict is `'not_c2'` is capped at `'possible'`, and a `'possible'` component with that verdict is left out of `ranks_with_possible` (what the GUI's Quick View fills): on the real OAGI_INTERPARTICLE the levels are `['recommended', 'possible']` as before, but `ranks_with_possible` is **[2, 1]** instead of [2, 2] (the OA component reads `not_c2`, SNR2 7.0; its rank-2 Rg was 28.1 A against 24.9 A at rank 1). On the known-truth cells without a c^2 term (a plain species, a composition change) the verdict is never `c2` and the level never `recommended`; with the matched filter alone a minor component next to a strong one was `recommended` in 30-50 % of the seeds of the OAGI-like simulations. (2) A long-range effect (R_eff 122 A, K = 0.3; the real SAMPLE3 range) is missed by the matched filter, the Guinier-region rule and the verdict, but the lowest-q intensity is suppressed: when the low-q ratio of the data is below the threshold of the ranks hint (0.95), the strongest component gets `'possible'` instead of `'rank 1'` (route `'low_q_ratio'`), unless its verdict is `not_c2`; `rec.info` has the ratio and the threshold and the `repr` prints them next to the verdicts. Unchanged on the bundled samples (SAMPLE3 `recommended`, SAMPLE1, SAMPLE4 `rank 1`) and on the real OA-alone data (`rank 1`, with one or two components); `ranks` (strict) is unchanged apart from the cap. Not measured on the 248-set inventory.
- **The c_inj bound of the EDM rigorous optimizer follows a start outside the usual bounds** (#477; the change is in molass-legacy `EdmParams.get_xr_per_comp_bounds`, which this needs: **Requires** the molass-legacy after 1.7.5). The default EDM estimate of OAGI_INTERPARTICLE has `c_inj` 9.37 for one component, above the cap 5.0: scipy clipped the start into the bounds, which is another model. Now the start is inside (`rigorous_bound_report` of the OAGI EDM start: no parameter outside; start SV 79.19, unchanged). A weak component whose `c_inj` is below the floor of the usual bounds (0.02 x the largest) gets a floor around its own start. Not measured: whether the clipped start harmed a run (the open question of #477); the other material cases (mapping intercept, UV scale, `t0`) are not changed.

### Added
- **A rank-2 component whose second direction is not a c^2 term says so, and the rank-1 Rg is shown beside the rank-2 Rg** (#487, from #485; the verdict is carried into the rank-2 report and warning; `recommend_ranks()` uses it, see **Changed (behavior)**). `rank2_report()` has a finding `second_direction_not_c2` for a rank-2 component whose peak window reads `'not_c2'` or `'unclear'` in `second_direction_report()`, with the verdict, SNR2 and the Rg with and without the correction; `get_xr_matrices()` emits its text once per decomposition and rank vector as a `UserWarning` (not for `get_xr_matrices(ranks=...)`, which is a comparison asked for on purpose, and never failing the call, #481). `decomp.get_rg_info()` has `rg_rank1` (the Rg of the uncorrected profile; equal to `Rg` at rank 1) and the diagnostics menu shows it. Why: on known-truth data rank 2 raised the Rg by +1.4 to +3.0 A where there was no c^2 term, and the verdict was never `'c2'` there (molass-researcher experiment 95); on SAMPLE3 (verdict `c2`) nothing is added. Fire rate on the five bundled samples with rank 2 forced on every component: 1 of 12 components (SAMPLE4, one of two components; SAMPLE4 as one component reads `not_c2`, Rg 26.3 -> 24.1 A); not measured on the 248-set inventory (the warning needs a rank-2 request, which the GUI makes for 'recommended' and 'possible' components).
- **`decomp.diagnostics()` / `ssd.diagnostics()`: the reports that apply to this object now, with the call filled in and the disagreements flagged** (#491; `molass.Diagnostics`). One line per report: the call for this object (`decomp.second_direction_report(frames=decomp.get_component_windows()[0])` per component), what it tells, a cost note and a status (`applicable`, `not applicable (reason)`, `already computed (cached)`); `rank2_report` is listed as not applicable until a component has rank 2. `run=True` runs the applicable ones (SAMPLE3, one component: 10 s) and prints their headlines per component (second-direction verdict and SNR2, recommended-rank level, Guinier window, bounds, the ranks hint with its low-q ratio; for the data the ranks hint, component count, peak truncation and error scale), then names the **disagreements** (a report for rank 2 against one that is against it, for example a ranks hint `[2, 2]` against the verdict `not_c2`). The decomposition is not changed, a report that raises is shown as failed, and `molass.Diagnostics.register(Diagnostic(...))` adds a report to the menu with one call. Not in the menu yet: the reports of a loaded rigorous result (`analysis_status`).
- **A task index of the public API, generated from the docstrings** (#490): `molass.api.find("frame window of a component")` (or `python -m molass.api "..."`) returns the best entries by plain keyword scoring over the summary, the `Use when:` line, the name and the `See also` names of the 952 documented public names of `DataObjects`, `LowRank`, `Decompose`, `Diagnostics`, `Guinier`, `SAXS`, `Testing`, `Rigorous` and `molass/__init__.py` (`molass/api_index.json`, built with `ast`, so nothing is imported); `molass/API_INDEX.md` is the same index as one markdown file (the entries with a `Use when:` line, by area) for the instructions of an AI agent. 41 entries have a `Use when:` line so far (the rank-2 reports, the component windows and Guinier window, the known-truth simulators and the error model, the analysis-folder functions); the others are found by name and summary. `python -m molass.api.build` rebuilds the files, and `tests/generic/005_api` fails when they are stale or when a public name added after this change has no summary or `Use when:` line (the names without one today are listed in `api_index_baseline.json`).
- **The Guinier window and the low-q ratio are public; the methods that take `frames=` or `ranks=` name the method that produces the argument** (#488). `decomp.get_rg_info()` gives, per component and at the current ranks, the Rg with the window it comes from (`min_q`, `max_q`, `start`, `stop`, `n_points`, `qrg_max`), the estimator (`rg_source`), the fit `score` and `low_score` (SAMPLE3: Rg 35.22 A from the window q = 0.0218-0.0368, index 23, not from the lowest q). `opts.info` of `recommend_decomposition_options()` has `low_q_ratio` (SAMPLE3: 0.81) and `low_q_threshold` (0.95), `ssd.low_q_suppression_ratio()` and `molass.Decompose.Recommend.low_q_suppression_ratio(xr)` give the ratio alone (no private import). The docstring of `second_direction_report` says that `frames=` are column indices of the trimmed matrix and points to `get_component_windows()`; `recommend_ranks`, `rank2_report`, `update_xr_ranks`, `get_xr_matrices` and the others got a `See also` block, and a test (`test_488_discoverability.py`) requires one for every public `Decomposition` method with a `frames=` or `ranks=` parameter.
- **`quick_decomposition(refine_tau=True)`** (#486): after the joint EGH fit of the default decomposition, the fit is restarted with the tau of each component set to fronting and tailing values and the best result is kept (never a worse objective). The sequential peel bounds tau at `tau >= 0` and the single Nelder-Mead run that follows stays near its start, so a fronting component could end with a tail: OAGI_INTERPARTICLE component 2 has tau / sigma +0.20 without and -0.60 with the refinement (least squares on the curve: -0.97; the `tau_limit` penalty of 0.6 stops it there), and the squared residual falls from 8.7e-3 to 6.2e-3. The default is **False**: on the bundled samples the refinement lowers the residual (SAMPLE1 -26 %, SAMPLE2 -3 %, SAMPLE3 -41 %, SAMPLE5 -6 %) but changes the components (SAMPLE3: the third apex moves from frame 202 to 228), which the calibrated rules (`recommend_decomposition`, ratio bounds) were not checked against. molass-gui asks for it when its Fronting choice is Allow all.

### Fixed
- **`fork_analysis(..., decomp_params={'num_components': n})` no longer fails on the per-component `fronting` / `xr_ranks` of the source recipe** (#492). A source with `"fronting": [true]` and a fork to two components stopped with `fronting has 1 entries, the decomposition has 2 components`; those entries now are dropped when the number of components changes (the fork's `fronting=` and `update_xr_ranks` set them for the new number) and `recipe.json` says so (`forked_changes.dropped_per_component`). A fork that keeps the number keeps them.

### Requires
- molass_legacy 1.7.6 or later (the `c_inj` bound of the EDM rigorous optimizer, #477).

## 1.4.2 (2026-12-16)

Headline: the EDM upgrade and the rigorous EDM start made reliable (the estimate follows the evidence, the bounds `b_bounds` and `a` hold, the start Rg of rank-2 components), defaults decided from stated principles with a stance record and warnings, and explainers: `describe_objective()`, `explain_component_count()`, `rigorous_bound_report()`.

### Changed (behavior)
- **The start vector of a rigorous run takes the apparent Rg (Guinier at rank 1) as the Rg parameter of a component of rank 2** (#472; `molass.Rigorous.SeedRg`, EGH and EDM; `SeedRg.MODE = 'corrected'` restores the old start). The objective compares the optimizer's Rg parameters with the observed (uncorrected) Rg curve, and the Guinier Rg of a rank-2 profile is the Rg after the interparticle correction, up to 4 A higher. On the 11 held-out sets with a recommended rank 2 the start SV rose by a median of 0.44 (one set 2.0 lower, one EDM start from invalid to 76; molass-researcher experiment 92). Components of rank 1 are unchanged; `score()` of a decomposition with rank-2 components shows the new start SV.
- **`upgrade('edm')`: the estimate frees `b` only where fronting is allowed *and* the quick EGH fit shows it; the result carries the analyst's `fronting_flags`** (#474). Freeing `b` for every component in the estimate (`fronting='allow'`, `MOLASS_FRONTING=allow`, a recipe with all components true) was not better on average (molass-researcher experiments 77, 86) and displaced a component onto the main peak in one case (OAGI_INTERPARTICLE ranks [2, 1]). The flags still govern the rigorous bounds, the recipe and the GUI header. `'auto'`, `'forbid'` and `'legacy'` give the same result as before.
- **`upgrade('edm', b_bounds=...)` holds the bound in the second pass too** (#473): `refine_edm_per_component` ignored it (`b` down to -5000 with `(-3, 0)` in 22 % of 248 sets).
- **The EDM bound of `a` of the rigorous optimizer follows the start** (#475; needs molass-legacy with `EdmParams` `abeb88bc` or later): the cap 5.0 clipped a start with a larger `a` (OAGI_INTERPARTICLE: 110 and 163), every basin-hopping job began from SV 48 and the run never improved on its start (17 % of 248 sets have an `a` above 5.0 after the upgrade).
- **`upgrade('edm')` turns a soft prior on the area shares on by default when the analyst stated `proportions`** (#461; tolerance `proportions_tolerance=0.03` share points); `quick_decomposition` records `num_components`, `proportions` and `xr_peakpositions` as the analyst's stance.
- **`optimize_rigorously(num_jobs=N)` reseeds the optimizer in every round: round `r` uses `seed + r`** (#460). Before, every round used `seed`, so a round that did not improve was followed by an exact replay of itself (same start, same seed, deterministic search). Round 0 is unchanged, so a one-job run and the first job of a multi-job run still reproduce the GUI run of the same recipe and seed (#408); later rounds of a `num_jobs > 1` run differ from earlier versions. `seed.txt` of each job says its seed; `recipe.json` keeps `seed`.

- **The one-peak XR-UV mapping warns when the width mapping fits the shapes better than the EGH-moment mapping** (#455): `MappingInfo.width_check` records the half-height spans, both slopes and the shape correlation of both mappings; the mapping itself changes only with `molass.Mapping.SimpleMapper.APPLY_WIDTH_CHECK = True` (default False: the rule failed its criterion in molass-researcher experiment 75).
- **`adapted_decomp_result` warns with the dropped components and their area proportions** (#458); `Curve.max_i` / `max_x` / `max_y` are computed on first access.
- **The Rg axis of the elution plot follows the model and the confident points** (#459): upper limit 1.5 x max(model Rg, 95th percentile of the data Rg with score >= 0.5), the old autoscale as fallback; `rg_ylim=` overrides.
- **`fork_analysis()` checks `num_jobs` / `async_` before anything is made** and the plan has `ForkPlan.estimated_seconds` (#468); `AnalysisInfo.describe()` starts with the result and names shares and parameters (#467).

### Added
- **`info.rigorous_bound_report()` and `molass.Rigorous.rigorous_bound_report(optimizer, params)`** (#470, #475): every parameter of the vector of a rigorous run that is on or outside a bound of the optimizer, with its name (`b of component 2`, `Rg of component 1`, `mapping slope`, `Dz`, ...), for the best result and for the start of its job (`report.start`); any model, elution, baselines, Rg, mapping, UV scales and the model's own parameters. Slow (it builds the optimizer). `info.bound_report()` stays the quick report of the bounds the library sets, with what the data remainder wants.
- **`ssd.explain_component_count()`** (#456): why `recommend_decomposition_options()` gives this number of components: the peaks of the EGH peeling, the spacing / sigma_sum ratio of every neighbouring pair against the merge threshold, which pairs merged, and the tau / sigma of the tallest peak fitted with a free tau (the peeling bounds `tau >= 0`; cytochrome C: -0.72, pair 1.33 kept apart).
- **`molass.Rigorous.describe_objective()`** (#457): the terms of the rigorous objective with weights, flags (`USE_RGCURVE_DEVIATION`, `EVAL_PEAK_DEVIATION`, ...) and the function that computes each, read from the code that runs; the docstrings of the two Guinier terms say which one is the default.
- **A warning before the rigorous run names a start outside the optimizer bounds** (#475: `a of component 1 = 110.8 (bounds 0.0001 to 5)`), instead of a silent clip; only a violation of more than 1 % of the width of the bounds is reported (a start of `tau` = -0.0007 or `a` = 0 is not), and the EGH model's own parameters, which the objective does not use, are left out. On 248 inventory sets about 35-40 % have such a start (mapping intercept, a `c_inj` below its lower bound, a negative UV scale, EDM `t0`; molass-researcher experiment 93); SAMPLE1, 2, 4, 5 and PROTEINS5 have none, SAMPLE3 a `tau` of -0.48 (EGH) and OAGI_INTERPARTICLE a `c_inj` above its upper bound (EDM).
- **`check_upgrade` warns about a component whose peak moved more than 2.0 widths of its source curve** (#471), about a stance the model cannot carry, a collapsed component and cost; `decomposition.stance_report`, `fit_quality()['stance_report']`; `get_volume_mass()` warns when the mass is nan (#465).
- **`upgrade('edm')` (and SDM, LKM, GRM) names options it does not know**, with a suggestion (#464).
- **`MOLASS_FRONTING=auto|allow|forbid`** sets the default fronting mode when none is given (the GUI Quick View has a Fronting choice since molass-gui#34).
- **`Decomposition.bound_report()`, `AnalysisInfo.bound_report()`** (#462) and a line per finding in `AnalysisInfo.summary()`: the parameters on a bound that the library sets (EGH `tau` / EDM `b` of a component that may not front, with what the data remainder wants; the EDM `c_inj` floor; the edge of the shared `e` range).
- **`upgrade('edm', proportions_weight=..., proportions_target=...)`** (#461): the soft prior on the area shares, opt-in with an explicit target; `Copilot/DEFAULTS_PRINCIPLES.md` records the principles the defaults follow (stance, carry-through, neutral where silent, feedback not verdict).

### Fixed
- `compute_scds()` works for a proportions decomposition (#452) and for a narrow component, and returns one value per component (`nan` for a component that is not evaluated; `scd_to_rank(nan)` is rank 1) (#453).
- `upgrade('edm', b_bounds=...)` holds in the second pass (#473, listed above), the rigorous EDM bound of `a` (#475, listed above).

### Requires
- `molass_legacy>=1.7.5` (the bound of `a` of the EDM rigorous optimizer, #475). With an older `molass_legacy` everything else works; a start with `a` above 5.0 is then clipped as before, and the new warning before the run names it.

## 1.4.1 (2026-12-09)

Headline: a run API for reproducible and stoppable optimizations (`seed`, `stop_analysis`, `live_status()['error']`), result interpretation (`Score.explain()`, `get_pr()`, `get_r_matrix()`), the recipe pipeline without a finished job, and one notation for the time parameters of the elution models.

### Changed (behavior)
- **`edm_curve(..., t0=...)` warns** (#451): the keyword is now `tI` (injection instant); `t0` stays as a deprecated alias with the same result.
- **`ssd.quick_decomposition()` warns on trimmed data whose baseline is not corrected** (#406): the recipes and the tutorials correct first and the results differ (`ssd.is_corrected`; `AnalysisInfo.trimmed` is such data on purpose).
- **The optimizer subprocess of `optimize_rigorously` gets a settings and log folder of its own** (`MOLASS_SETTINGS_NAME`, named after the analysis folder, unless you set the variable), so parallel runs never share it (#410); `RUN_MANIFEST.json` records it (`settings_name`).
- **In a Jupyter kernel the progress bars are text bars** in the cell's stdout stream (at most one update a second), not `tqdm.notebook` widgets, whose saved form is a frozen `0%` frame (#256); `MOLASS_PROGRESS_STYLE=widget` brings them back.
- **`rebuild_decomposition_from_recipe` says when the quick decomposition returns another number of components** than the recipe asks for, instead of a later error about `fronting` (#406).
- **`rank2_report()` states what the propagated error is** (#440). Each rank-2 entry has `uncertainty` (`statistical_only`, `rel_guinier`, `cond_c_c2`, `outside_fraction`, `finite`), the `repr` has one line about it, and the new finding `uncertainty_not_informative` appears when the median `Pe / |P|` in the Guinier region is 1 or more, or `Pe` is not finite. `Pe` itself is unchanged.
- **`get_xr_matrices()` and `get_uv_matrices()` return namedtuples** `XrMatrices` / `UvMatrices` `(M, C, P, Pe)` (#444). They are tuples: unpacking and indexing work as before.
- **`load_analysis()` prints a first line and one line per stage** when it rebuilds the decomposition without a `progress_cb` (#446), also when the output is not a terminal; `molass.set_progress(False)` silences them.

### Added
- **`optimize_rigorously(seed=1234, threads=None)`** (#408, #410): the random seed of the optimizer (passed to the subprocess, recorded as `optimizer_seed` in `recipe.json` and `seed` in `RUN_MANIFEST.json`; same recipe, data and seed give the same trajectory; `fork_analysis(seed_value=...)`), and a limit for the threads of the numerical libraries of the subprocess.
- **`molass.stop_analysis(folder, after_job=None, force=False)`** (#409): a stop request from any process (the file `optimized/STOP`), honored between jobs by the `num_jobs` loop; `force=True` also terminates the optimizer subprocess; `analysis_status(folder).stop_request` and its summary show it.
- **`RunInfo.live_status()['error']`** and the manifest's `error` (#205): a subprocess that died before its first callback is reported (the last line of the traceback, the file to read) with phase `'failed'` instead of looking idle.
- **`Score.explain()`, `Score.sv_saturated`, `Score.valid` / `reason`** (#407): which major score dominates `fv`, a warning that `SV` saturates at -100 (fv above 3), and a flag for the bad-parameters value of the optimizer.
- **`Decomposition.get_pr()`** (#200): P(r) of the components through the DENSS transform (`PrCurve`: `r, P, Perr, dmax`, `rg`, `I0`, `mwVp`, `mwVc`); the Dmax estimate takes about 40 s per profile, `dmax=` skips it.
- **`Decomposition.get_r_matrix()`** (#447): `P_true = P_svd R` with its polar factors, singular values, `|det R|`, angles, non-negativity window and the dual picture for the elution curves, conventions explicit; reproduces the SAMPLE1 numbers of Supplementary Text S1.
- **`AnalysisInfo.quick_decomposition(**hints)`**, `rebuild_decomposition_from_recipe(recipe_dict, in_folder=..., decomp_params=...)` and `molass.fork_analysis(src, new, decomp_params=...)` (#405, #406): the recipe pipeline with other quick-decomposition hints, no folder, no finished job of the source; `recipe.json` records `forked_changes`.
- `InterparticleCase.to_ssd()` (#449): the cases of `molass.Testing.interparticle_cases` (several components, the baseline / drift / aggregate / overlap controls) run through `trimmed_copy().corrected_copy().quick_decomposition(n)`; same arguments as `InterparticleFrames.to_ssd`, UV matrix from the true curves (a nucleic-acid share of 0.1 per component makes the spectra differ).
- `get_xr_matrices().P` / `.C` by name, `Decomposition.get_xr_matrices` docstring names `xr.jv` (frame numbers) next to `xr.qv` (#444, #445).

### Fixed
- Clarified the EDM, LKM and GRM time parameters (#451): `edm_curve(..., tI=...)` is the injection instant, the old `t0=` keyword warns and remains an alias, and `EdmComponentCurve.tI` exposes the same value. LKM/GRM `t0` is documented as the hold-up time on the frame-number axis counted from frame 0 when frame-based, and EDM/LKM/GRM docstrings call `R` the retention ratio; incorrect SDM parameter tuples are removed from EDM docstrings.
- Documented what the soft-bounded `K` is (#450): a continuous number, stable over noise seeds (not quantised), the lowest-q window mean of `|B/A|` of the plain fit, below the model strength at the lowest q of the data (`Phi(2 q R_eff) < 1`) and dependent on the concentration curve used (about 0.09 instead of 0.17 at four times the stated noise, where the refinement ends at a bound); `SoftBoundedInfo` docstring and a test of `estimate_envelope_K`.
- Documented, tested and measured what `compute_propagated_error` is (#440): exact for the plain fit of a given curve matrix; for a rank-2 corrected profile the statistical error only, a lower bound that was 1.4 times too small at low q and 2-4 times too large at mid and high q against the scatter over noise draws (hard-sphere truths, stated noise).

### Requires
`molass_legacy>=1.7.4` as in 1.4.0 (no newer legacy is needed), Python 3.12 to 3.14 as before. `molass_gui` 0.8.0 (`molass>=1.4.0`) works unchanged with this version (its 232 tests pass).

## 1.4.0 (2026-12-03)

Headline: a per-component rank recommendation (`recommend_ranks`), a check of what the rank-2 correction does to the lower-q Guinier plot, and rank profiles that do not change the decomposition.

### Changed (behavior)
- **`rank2_report()` has more findings and lines** (#435, #436). Each rank-2 entry adds `extensibility` and the findings `rank2_adds_bend`, `lowq_upturn`, `components_degenerate`, `extensibility_unavailable`,
  and `truncated_end` / `truncated_start` when a peak is cut by the data boundary; the `repr` has a line for the lower-q Guinier plot and the median ratio of the refined curve (#442). The findings behind the
  `UserWarning` stay first and `warnings` is unchanged. `recommend_decomposition_options().reasons` and the notes of `second_direction_report()` can name a truncated peak.
- **The propagated error `Pe` of a corrected profile can be much smaller** (#440): where the denoised matrix kept a numerical direction (relative size ~1e-14), the old error was 1e8-1e9 times the profile;
  elsewhere `Pe` is unchanged. See Fixed.
- **`recommend_ranks()` no longer changes the decomposition** (#441): it used to set `xr_ranks` temporarily and restore `[1, ...]` where the original was `None`; it now leaves `xr_ranks` and the caches alone.
- **`walk_folders` applies its `filter` now** (#430). The rejection branch was a no-op (`yield from []` without `return`) and the recursion did not pass `filter` on, so excluded folders were
  returned anyway; and `default_filter` returned the opposite of its documentation, so `_micro` folders were the only thing it kept. A rejected folder (with everything below it) is now skipped,
  a custom `filter` is passed on in the recursion, and `default_filter` excludes `_micro` folders as documented. On a local collection of 207 top-level folders, `walk_folders` returns 261
  folders instead of 264 (the three `_micro` ones are gone); the analysis outputs it still returns are the point of `inventory()` below.
- **Bounded LRF no longer clips B(q) below `b1 = pi/R`** (#411). `coerce_bounds` (and so `apply_bounded_lrf` and
  `Decomposition` with `xr_ranks=[2]`) applies the envelope `1/(q*L*R)^2` only for `q >= pi/R`; below that the plain
  rank-2 A(q) and B(q) are kept. The envelope is the large-x asymptote of the hard-sphere function, not a bound at low q,
  and the interparticle correction lives at low q: when B(q) had more structure at higher q than a hard sphere of radius
  `sqrt(5/3)*Rg` (non-spherical particles, long- or short-range interactions) the old code could remove real B(q) at low q
  and add it to A(q) (Guinier Rg 38-54 Å instead of 33 Å in simulations). For hard-sphere-like data and the real SAMPLE3
  the result is unchanged (identical at low q); the high-q clipping that suppresses the noise of the rank-2 solution is
  unchanged. Returned `bq_bounds` is still the envelope at all q; only the clipping is restricted.
- **A rank-2 component without the stated error now raises a `ValueError`** (#421) naming the cause and the options
  (supply `xr.E`, or use rank 1), instead of a bare `TypeError` from the seed step; it applies to both rank-2 methods.
- **The SVD denoising of the X-ray matrix is whitened** (#418). `compute_lowrank_matrices` (so `get_xr_matrices` for every rank)
  divides each q row by its median stated error before the rank-k SVD (`get_weighted_denoised_data`), when `xr.E` is available;
  without `E`, and for the UV matrix, the plain SVD is used as before (`compute_lowrank_matrices(..., whiten=False)` gives the plain SVD).
  The stated error varies strongly with q, so the unweighted SVD could be dominated by the noisy lowest-q rows: in 14 simulated
  truths the low-q error of A(q) was 0.072 against 0.017 when the lowest q (about 0.008) was kept, and the same when it was not.
  On the real SAMPLE3 the result is practically unchanged (Guinier Rg 34.28 and 34.30 Å).

### Added
- **A data-set inventory from the file listing only** (#430). `molass.DataUtils.inventory(root, depth=4, exclude=DEFAULT_EXCLUDE, min_frames=90)` answers "what are the measurement folders
  under this root?" without loading anything (milliseconds per row, against seconds for a `SecSaxsData` load): one row per folder with at least 11 `.dat` files, with `folder`, a file-name-safe
  `id`, `n_frames`, `has_uv` (a `.txt`/`.mtd` file in the folder or a `spectra` folder next to it; the loader decides in the end) and `excluded_reason` (`None` for a measurement; an excluded
  name part such as `analysis`, `averaged`, `-stain`, `_original`, `CirAve` — the legacy serial walker's rules, `DEFAULT_EXCLUDE` — or too few frames). On the local collection the rules keep
  257 of 341 candidates, reproducing the hand-written inventory of molass-researcher experiment 68 exactly up to its author-excluded sets.
- **A model-free main-peak shape summary** (#431). `curve.peak_shape()` (XR and UV i-curves; shorthand `ssd.xr.peak_shape()` / `ssd.uv.peak_shape()`, optional `pickat`) returns a `dict`
  (one-line `repr`) for the main peak — the tallest major peak, read inside the window from the valley to the neighbouring major peak on each side: `apex`, `height`, `snr` (height over the
  noise scale of the curve; below about 20 the shape is not reliable), `window`, the half-height asymmetry `As50` and `As10` (the half-width behind the apex over the one in front, at 50 % and
  10 % of the height; below 1: fronting; `None` when the curve does not fall below that level inside the window), `width50`/`width10`, and the moment `skewness` between the 10 % points. The
  curve is median-filtered (7 frames) before the apex search so that a one-frame spike is not taken as the apex. Why: the only fronting handle was the `tau` of an EGH component, and a
  recommended decomposition often carries the asymmetry in extra components, so `tau` reads about 0 for clearly fronting peaks (5 of 13 author-picked fronting sets in molass-researcher
  experiment 68; e.g. 20230303/HasA: As50 0.47 in XR and UV, two components with `tau` 0.01 and 0.00). Validated against the reference implementation (`68e_focus.py`): SAMPLE3 As50 0.55-0.56
  in XR and UV, 20230303/HasA 0.47, 20171203 0.77-0.84.
- **A fit-quality verdict for every decomposition, and `upgrade()` warns when the new model fits much worse** (#427). A model upgrade could return a bad fit without any signal, and the failure
  then showed up somewhere else (`upgrade('edm')` on 20180526/OAGI: a collapsed component whose first symptom was "SVD did not converge" in the rank-2 step, #426). `decomposition.fit_quality()`
  returns a `dict` (one-line `repr`) with the relative residual of the component curves against the XR elution curve, the same for the decomposition this one was upgraded from (`source_decomp`,
  normally the EGH fit) and the ratio, per component its peak height against the source component it replaces (collapsed fits are 0.00-0.03, healthy ones 0.08 and more), whether every curve is
  finite, and a verdict: `'ok'`, `'poor'` (the residual is at least 3 times the source fit's and at least 0.15 — a provisional rule from the EDM upgrades of 38 local data sets, median ratio 1.11,
  90th percentile 1.82, the three poor fits 0.244/0.072, 0.478/0.143 and 0.201/0.064) or `'failed'` (a component curve is collapsed or not finite, the #426 detection, now shared in
  `molass.LowRank.FitQuality`). `upgrade()` (every model) issues a `UserWarning` with the numbers and the suggestion (another `num_components` or other peak positions, or stay with the source
  decomposition) when the verdict is `'poor'` or `'failed'`, and `plot_components()` appends the verdict to the `'auto'` title when it is not `'ok'`. Example: the OAGI EDM fit (residual 0.20
  against 0.064: the second peak is missed, the first is described by both components) now says so at the upgrade instead of failing later.
- **Named access to component-curve parameters** (#432). The meaning of `params[3]` depends on the model (`tau` for EGH, the isotherm curvature `b` for EDM), so reading it by
  position is right for one and silently wrong for the other. `ccurve.param_dict()` gives `{name: value}` with the model's own names (EGH `H, tR, sigma, tau`; EDM `t0, u, a, b, e, Dz, c_inj`;
  LKM, GRM and the four SDM variants the arguments of their PDFs), `ccurve.param_names()` the names, and `ccurve.tau` / `ccurve.b` read those two parameters and raise an
  `AttributeError` that names the model's parameters (and points to `skewness()`) where the model has none. `get_params()` is unchanged. A UV component curve points to its `xr_ccurve`.
- **`recommend_decomposition_options()` says why** (#433). The returned dict (now a `RecommendedOptions`, a `dict` subclass: same keys, `quick_decomposition(**opts)` unchanged)
  has a `reasons` attribute with one plain sentence per decision, and `opts.explain()` joins them, e.g. for SAMPLE3 "3 overlapping EGH peaks (spacing/sigma_sum < 1.3) are
  taken as one component: the whole curve is fitted as one (proportions=[1] is trivial)" and "ranks=[2]: the lowest-q intensity is 0.81 of the Guinier extrapolation (< 0.95), ...".
  `proportions` with one component is trivial, with several an equal-area split of less certain parameters; the docstring now says so per key.
  `confirm_with_uv=True` adds the peaks it left out.
- **`decomposition.second_direction_report(frames=None)`** (#417; `molass.LowRank.second_direction_report(qv, M, E, frames)` on arrays): what is the second direction of a rank-2 matrix, a pure c^2 term
  of one species (an interparticle effect) or another time profile (a second species, composition drift, aggregation, a baseline error)? SRR, SCD and SNR2 cannot tell them apart (the same
  2-dimensional subspace); the report reads the structure inside it from the data alone (no UV curve, no structure-factor model, no known concentration curve): **SNR2** as a gate (below 3 nothing
  is read), a **baseline-direction flag** (SNR3 and the distance of the flat vector 1/e(q) from the top-2 / top-3 subspace; floor about 0.1-0.2 % of I0), and four time-side indicators with their
  provisional reference ranges from simulations: **closure** (a time direction in the subspace whose square is also in it), **CEF** with c = the first singular vector, **parity** of the extra
  direction and **hysteresis** (rise against fall at equal concentration, normalised by the noise scale). Evidence, no verdict, no thresholds; the `repr` is a short text. The data of a
  decomposition with several components need `frames=(start, stop)` of one peak. Validated on simulations (molass-researcher experiment 67: interparticle, species with a shift or a width change,
  drift, ramp) and the real SAMPLE3 (SNR2 6.8; closure 0.048, CEF 0.962, parity 0.023: near the interparticle ranges, no baseline direction). Limits: a monomer-dimer equilibrium has the same c^2
  time structure and reads like an interparticle effect; the reference ranges were obtained at SNR2 of 8 and more; the q side (where in q the extra signal sits) is left out because it was not robust
  to the region edges (molass-researcher#15).
- **A plain verdict in `second_direction_report()`** (#424): `report.verdict` is one of `'none'` (SNR2 not above 3: no evidence either way, not "no effect"), `'baseline'` (baseline flag `likely`:
  undetermined, correct the baseline first), `'c2'` (CEF >= 0.93 and closure <= 0.06: consistent with a pure c^2 term, an interparticle effect or an association), `'not_c2'` (CEF < 0.8 or
  closure > 0.10: another time profile) and `'unclear'` (in between), checked in this order; `report.headline` and `report.meaning` are its wording, the `repr` starts with it, and the flag `possible`
  adds "a small baseline error cannot be excluded". `molass.LowRank.SecondDirection.second_direction_verdict(snr2, baseline_flag, cef, closure)` is the rule on numbers (thresholds `VERDICT_*`);
  parity and hysteresis are not used. On simulated truths (molass-researcher experiment 68: 80 truths x 20 seeds, noise x1, x2.5, x4) a c^2 truth is read `'c2'` in 97-100 % of the runs above the gate
  and never `'not_c2'`, and species with a shift, with equal Rg, with a width change and drift are never read `'c2'` (84-90 % `'not_c2'`, the rest `'unclear'`); the gate leaves 1 / 25 / 38 % of the c^2 runs
  unread at x1 / x2.5 / x4; a baseline ramp of 0.5 % of I0 reads `'baseline'`. On 243 local real data sets: none 154, baseline 2, c2 8, unclear 14, not_c2 65 (no ground truth). A monomer-dimer
  equilibrium reads `'c2'`. The existing keys and numbers are unchanged (apart from the hysteresis value, #425, fixed below); the verdict does not use it.
- **Findings and impact of the rank-2 correction** (#423). `SoftBoundedInfo.findings()` and `BoundedLrfInfo.findings()` return `molass.LowRank.Findings.Finding` records
  (`code`, `text` = the library's own warning text, `plain` = a plain-language text, `region` = the part of the profile affected, `check` = a suggested check, `values`);
  `warnings_list()` and the `UserWarning` texts are unchanged (they are the `text` of the findings). `decomposition.rank2_report()` has per component `findings`
  and `impact`: the Rg of the corrected against the uncorrected (rank 1) profile under both conventions with the change in %, and the change of the shape of A(q) against
  rank 1 per region of `q*Rg` (Guinier < 1.3, mid 1.3-3.5, high >= 3.5; median and largest |change| in %, the ratio normalised at the high-q region because the units of
  A differ between the methods). The report text shows the plain findings and says that the thresholds are provisional: a finding is not a risk level.
- **`molass.LowRank.correct_interparticle(M, c, qv, error=, method=, rg=)`** (#414): the interparticle correction of one component on arrays, without a `Decomposition`
  (comparisons, tutorials, stress tests, papers). `method` is `'soft_bounded'` (default), `'bounded'`, `'simple'` (the plain c^2 fit) or `'rank1'` (no correction); the
  Synthesized splice is not offered. The concentration curve `c` is a required argument; `rg` overrides the Guinier Rg that seeds the bound (the Bounded LRF's `R`; the
  soft-bounded LRF's `sigma` and cut-off, through the new `rg_fixed` argument of `apply_soft_bounded_lrf`, which the library path never sets). Returns an
  `InterparticleResult` (`A`, `B`, `c_used` (the refined curve for the soft-bounded LRF), `rg`, `info`, `warnings`). For one component with the library's curve and the
  stated error it gives the same A(q) as `Decomposition.get_xr_matrices()`.
- **`decomposition.rank2_report()`** (#420): what the rank-2 correction did, per rank-2 component, in one call (empty when no component has rank 2). For the soft-bounded LRF:
  K, sigma, L, the cut-off, the mean weight in the mid-q region, the envelope-violation fraction, the curve refinement (ended at a bound or not, the largest change of the
  curve at peak 1), the Rg of the corrected and of the uncorrected (rank 1) profile under the two conventions of `molass.Guinier.rg_conventions`, and the warnings
  (the texts of the `UserWarning`, kept when `warn=False` or when the result is cached); for the Bounded LRF the clipped fractions and `L_penalized`. The `repr` is a
  short text for a status record.
- **Which points the Rg comes from** (#419). `RgEstimator` has a readable `repr` (Rg, q interval, number of points, `q*Rg` at the upper end, `rg_source`,
  `score`, "(low)" below `LOW_SCORE_WARN = 0.6`, provisional) and `describe()` (the same in lines, with a note on a low score); `molass.Guinier.rg_conventions(q, I, e)`
  returns the Rg of the adaptive interval and of a fixed `q*Rg < 1.3` fit started at the lowest q, with the intervals and the spread. On the real SAMPLE3 peak
  profile: uncorrected 35.22 (adaptive, q 0.0218-0.0368, 29 points, score 0.51 (low)) against 30.3 Å (from the lowest q); soft-bounded 34.22 against 33.45 Å.
- **Soft-bounded LRF** (`decomp.set_rank2_method('soft_bounded')`; **the default for rank-2 components**, `set_rank2_method('bounded')` gives the earlier Bounded LRF): a second way to correct rank-2 (interparticle) components, replacing the hard clip as the default
  (the result of the step is cached per decomposition until the ranks or the method change; the curve refinement takes a few seconds). The envelope of the Bounded LRF, `|B/A| <= K min(1, L 3/(q sigma)^2)`, is used as a **soft bound** instead of a hard clip:
  per q the plain c^2 fit gives B/A with its error `s_r`, and the ratio is multiplied by the weight `tau^2 / (tau^2 + s_r^2)` (`tau` = the envelope), so it is the
  plain quadratic correction at low q, zero at high q and a noise-weighted blend between (no switch point, no shape model of B(q), no sign constraint; the form of
  a Wiener filter, or the posterior mean under a Gaussian prior of width `tau`). K is the largest significant sliding-window mean of `|B/A|` over q < 0.035
  (`k_rule='peak'`; `'mean'` gives the first version, the mean over 0.018-0.035): on the real SAMPLE3 the effect sits below q = 0.016 and the window mean removed it. The envelope has a general ground: a hard core makes the Mayer function jump at
  contact, which bounds the interparticle term at every q whatever the soft part of the potential does. By default the concentration curve is refined first
  (`molass.LowRank.ConcentrationRefine.refine_concentration`; no UV curve needed) and the matrix is denoised with a whitened SVD
  (`molass.LowRank.LowRankInfo.get_weighted_denoised_data`, each q row divided by its median error). The result is in `decomp.soft_bounded_info[k]`
  (K, sigma, cut-off, the plain-fit ratio with its error, the bound, the weighted ratio, the weight in the mid region, `violation_fraction`, the refined c)
  with a `UserWarning` (small K, refinement at a bound, envelope violated, high lowest q). On 14 simulated cases (Pedersen 1997 shapes x hard-sphere, sticky, Yukawa
  and RPA interactions, stated noise) it was the only candidate without a catastrophic case (worst mid-q error 31 against 91-498 for the others); with the true c it is
  not more accurate than the plain simple LRF at mid q. Simulations only; an adhesive shell and particles without a hard core violate the bound; strong effects keep a
  truncation floor. `Decomposition.get_xr_matrices()` returns the unchanged elution curves `C`; the refined curve is in the info.
- **Bounded LRF diagnostics** (#413): `decomposition.bounded_lrf_info[k]` now also has `cutoff_q` (`b1 = pi/R`, which follows the Rg
  given to the method), `band_upper_q` (`1.5 b1`), `clipped_fraction` and `moved_to_A` (what was moved from B(q) into A(q), relative to A,
  for `below_b1` (always 0 since #411), `band` and `above_b2`), `max_move_in_band`, `L_stage1` / `L_penalized` (the stage-1 penalty
  `L >= 2` is active), `q_min_used` and `c1`; the concise `repr` shows them. A `UserWarning` (once per location; `warn=False` in
  `apply_bounded_lrf` silences it) names the reason when more than 30 % of the band points are clipped, `L` sits at the penalty bound, `K` or
  `L` is negative (the stage-1 fit did not find the hard-sphere shape), or the lowest q used is above 0.02 1/A. The thresholds are provisional.
  Note: clipping above `b2` (90-100 % of the points, also on data without an interparticle effect) is the noise suppression of the method and
  is not a warning. `estimate_KL(..., return_stage1_L=True)` also returns the stage-1 L.
- **`molass.Testing.interparticle_frames(A, B, c, qv, error, noise_scale=1.0, seed=0)`** (#415): frames
  `M = A c + B c^2 + noise` with the truth attached (`A`, `B`, `c`, `K`, `R_eff`, `truth_on(qv)` for any q grid, because the
  automatic trimming changes the grid with the noise and the interaction) and `to_ssd()` (a `SecSaxsData` with a UV matrix
  proportional to the true concentration, so that the whole chain can be run). Helpers: `hard_sphere_B` (`-K Phi(2 q R_eff) A`),
  `sphere_form_factor`, `debye_form_factor`, `ellipsoid_form_factor`, `scale_axes_to_rg`, `effective_radius` (orientation-averaged
  excluded volume of a tri-axial ellipsoid). `noise_scale` multiplies the stated error (1 = the stated level).
- **`ssd.xr.error_scale()`** (#416): the true scatter of the data in units of the stated error `xr.E`, per q region, estimated
  without any model from the fourth difference over neighbouring frames (1 = the stated error is right, 2.5 = 2.5 times too
  small). Recovers a known noise factor within a few percent; emits a `UserWarning` for regions outside 0.67-1.5
  (`warn=False` to silence). A reduced chi-square of a fit cannot give this number because a wrong model inflates it in the
  same way: on SAMPLE3 the reduced chi-square of the component-curve fit is about 6 ("errors 2.5x too small") while this
  estimate is 0.94-1.0 for q >= 0.02 (the stated errors are right).
- **`Decomposition.get_curve_fit_report()`** (#416): per q region the `s = sqrt(chi2/dof)` of the fit with the component curves
  against a free SVD fit of the same rank; `report.misfit_regions()` lists where the curves, not the stated error, are what
  does not describe the data (SAMPLE3: the EGH curve gives up to 5.6 near q = 0.035, a free rank-1 fit 1.0-1.1).
- **A per-component rank recommendation** (#434). `Decomposition.recommend_ranks(with_r1=True)` says for each component whether the interparticle (rank 2) correction is supported, with
  four levels: `'recommended'` (a matched filter of the c^2 structure factor fits a low-q depression with a physical correlation length), `'possible'` (only the Guinier-region rule fires:
  check for overlap or other artefacts), `'rank 1'` and `'undetermined'`. `.ranks` is 2 for 'recommended' only; `.ranks_with_possible` is 2 for 'possible' as well (on the simulated
  benchmark 94 % of the 'possible' runs were interacting, 1.7 % of the no-interaction controls were flagged, mostly by overlap). Needs the stated error. Thresholds were fixed on simulations
  (Rg 24.5 and 35 A) and checked on three real data sets (SAMPLE3 recommended, OAGI_INTERPARTICLE recommended + possible, SAMPLE1 rank 1 throughout); the believed ranks are not established truth.
  Limit: on OAGI_INTERPARTICLE's second component the matched filter sees no q-shaped c^2 depression although its low-q depression deepens with its concentration; 'possible' is the right label there.
- **`rank2_report()` compares the lower-q Guinier plot with rank 1** (#435). Each rank-2 entry has `extensibility` (the departure `D` of ln I below q Rg 0.7 from the line fitted in q Rg 0.7-1.2, at
  rank 1 and corrected, and a `status`: `improved`, `adds_bend`, `upturn`, `straight`, `unchanged`) and the findings `rank2_adds_bend` (the correction increases that departure: on SAMPLE1's third
  component), `lowq_upturn` (attraction, aggregation or a baseline error: rank 2 is not expected to help), `components_degenerate` (condition number of the elution curves >= 5) and
  `extensibility_unavailable` (too few points below q Rg 0.7). OAGI_INTERPARTICLE and SAMPLE3 read `improved`. The findings behind the `UserWarning` stay first in `findings`; the thresholds are provisional.
  `K` is documented as the strength of the best-fitting low-q ratio, not a detection statistic. Not included: the c-regression ("is the low-q change a single-valued function of the concentration?").
- **`peak_truncation()`** (#436): is a peak cut by the start or the end of the data? `ssd.xr.peak_truncation()` (also `Curve.peak_truncation()`) compares the mean of the first and the last 10 frames
  with the apex of the first and the last major peak of the corrected i-curve (20 % or more flags `truncated_start` / `truncated_end`). The result is named in the `reasons` of `recommend_decomposition_options()`,
  in the notes of `second_direction_report()` when its window reaches the cut end, and as a `truncated_end` / `truncated_start` finding of `rank2_report()` for a component whose half-maximum window reaches it.
- **`second_direction_report(q_max=, q_min=)`** (#437), also on `Decomposition.second_direction_report`: the q window is a parameter instead of the module constant `Q_HI = 0.25` (the default stays: the verdict
  thresholds were obtained there). A report with another window says so in its notes: for a peak with a drift at high q the verdict can differ between q < 0.10 and q < 0.25.
- **`Decomposition.get_component_windows(level=0.5, as_frame_numbers=False)`** (#438): `(start, stop)` column indices per XR component (stop exclusive), ready for `second_direction_report(frames=...)`.
- **`Decomposition.plot_guinier_extensibility(component=None, ranks=(1, 2))`** (#439): the lower-q bend of the Guinier plot of each component at rank 1 and with the correction, side by side: the reference window
  (q Rg 0.7-1.2) shaded, the line solid there and dashed down to the lowest q, the points below q Rg 0.7 coloured by their departure (one colour scale per component), `D` and the Rg annotated; returns the numbers in `stats`.
- **Rank profiles without changing the decomposition** (#441): `Decomposition.get_xr_matrices(ranks=[2, 1])` and the context manager `Decomposition.using_ranks([2, 1])` leave `xr_ranks` and the caches as they were
  (`None` stays `None`), also when the block raises; the result of `ranks=` is cached per rank vector, rank-2 method and options. `recommend_ranks()` uses it, so it no longer changes the decomposition at all.
  `update_xr_ranks` documents that it changes the state.
- **The scale and the identity of the component curves** (#442): `Decomposition.get_component_curves(normalized=True, refined=False)` returns the library curves (peak 1, or on their own scale with `normalized=False`)
  or, with `refined=True`, the refined curve the soft-bounded correction used for the rank-2 components. `ComponentCurve.get_xy` says its `y` is on its own scale. `rank2_report()` adds the median ratio of the refined
  to the library curve and says that the refined curve is an effective curve for the c^2 model, not the EGH or UV curve.
- **`molass.Testing.interparticle_cases(...)`** (#443): several components with a chosen c^2 strength each and the controls that decide whether an indicator is specific: `case='baseline'`, `'drift'`, `'aggregate'`
  or `'overlap'` (default amounts 3 %, +-7 %, 3 %, 10 %), at any `noise_scale`; returns the frames with the truth (`curves`, `A`, `B`, `interacting`). One definition for the tests, the experiments and the paper figures.

### Fixed
- **The EDM start estimators no longer print** (#429). `EdmEstimatorImpl.guess` and the legacy estimators under it wrote `guess_init_params: M2= ...` and `area ratio= ...`
  to stdout for every component whenever they were called outside `upgrade()` (which already discards the legacy output, #398), for example
  `create_model('EDM').optimize_decomposition(decomp)`. They now log at DEBUG. The lines from `molass_legacy` go away with the matching `molass_legacy` change (the next release); with an older `molass_legacy` they still appear.
- **`plot_compact()` works for data without UV** (#428). It raised `AttributeError: 'tuple' object has no attribute 'uv_curve'` (`get_mapping()` returns the bare identity
  `(1, 0)` there), so the GUI's Naive View could not open XR-only data either. It now draws the XR elution (with `baseline=True` the baseline, the anomaly bands and
  the trimmed range) and the XR scattering at the peak. The UV panels are left out: `axes[1]`, `uv_ax`, `uv_curve`, `mp_curve` and `mapping` of the result are `None`.
- **The hysteresis of `second_direction_report()` is no longer over-normalised** (#425). The report divided the hysteresis by the noise variance estimated from the
  singular values beyond the third of the row-whitened window; each q row is whitened by its median error over the frames, so when the stated error varies along the frames
  (as the real ones do) that estimate is above 1 even for a correct error (1.29 on the SAMPLE3 grid and error column), and the hysteresis of a pure c^2 term read 0.72-0.85
  instead of about 1 (SAMPLE3: 0.69-0.72, now 0.99). It is now divided by the observed noise variance relative to the one the stated error implies
  (`tail3 / mean((E / e_row)^2)`), so a correct error gives 1 and a wrong noise scale still divides out. On the simulated truths of molass-researcher experiment 68 the
  values now agree with the displayed reference ranges (interparticle 0.95-1.06 at noise x1, x2.5 and x4; clean-peak drift 29; width-only species 1.26-1.7 at x1; the species
  with a width change are still not separated from an interparticle effect by the hysteresis at x2.5). Only the `hysteresis` value changes; SNR2, the baseline flag, closure,
  CEF, parity and the verdict do not use it.
- **`upgrade('EDM')` no longer collapses to zero curves from an absurd start, and the rank-2 step names the cause instead of "SVD did not converge"** (#426). The shared `t0` start of
  the shared-column EDM fit is the smallest of the per-component free-EDM estimates, which can be absurd (`20180526/OAGI`: -1619 for the frames 3-365, with `a = 30` and `e = 0.16`
  for the fronting first component): all starting curves were then zero, the gradient was flat and L-BFGS-B stopped at once, with a zero component (`b = -2017`, overflow in `exp(Beta)`).
  With Ranks = 2 the zero curve gave `scale = 0`, NaN and `LinAlgError: SVD did not converge` in `apply_soft_bounded_lrf`; with Ranks = 1 nothing failed and the decomposition was just useless.
  Now `optimize_edm_xr_decomposition` repeats the fit from shared `t0` starts at 0.9, 0.5 and 0.0 times the first EGH peak frame when the default result is collapsed (a component curve
  non-finite, below 1 permille of the data peak or below 5 % of its EGH component's peak, or a relative residual above 0.5) and keeps the lowest objective; `t0_restarts=False` switches it off;
  a `UserWarning` says "The EDM fit collapsed" when even the best result is. A fit that did not collapse is not touched: on 38 local data sets (the sets with a fronting component and some
  controls) the 34 healthy fits are identical to three decimals, and the four collapsed ones (relative residual 0.97-1.0 or a zero component) now fit (OAGI 0.598 -> 0.201,
  `20170209__OA_Ald_Fer` 1.000 -> 0.266, `20171118__Gactin` 0.972 -> 0.310, `20190305_2` 0.989 -> 0.325; the EGH fits have 0.06-0.28). Both rank-2 methods (soft-bounded and bounded)
  raise a `ValueError` naming the component when its elution curve is zero or not finite (`check_component_curve`). Limit: a restart picks the best of a few starts, not a good model: the EDM
  fit of OAGI still describes its first peak with both components and misses the second one.
- **The propagated error of a corrected profile no longer explodes on a low-rank matrix** (#440). `compute_propagated_error` used the default cut-off of `numpy.linalg.pinv` (1e-15), which kept a numerical
  direction of relative size 7e-15 in the denoised matrix; a corrected profile with a part outside the nominal subspace then had an error 1e8-1e9 times the profile (reproduced on a synthetic rank-4 matrix: median
  relative error 9e8, now 0.19). The cut-off is now the numerical-rank tolerance `max(shape) * eps`. This is the linear propagation of the stated error through the pseudoinverse, not a validated uncertainty of the
  nonlinear correction; that is not solved here.

### Requires
`molass_legacy>=1.7.4` (the EDM start estimators no longer print), Python 3.12 to 3.14 as before.

## 1.3.0 (2026-11-18)

Headline: continue an analysis in a new folder under another elution model (`molass.fork_analysis`),
the score of a loaded result equals its stored value, and the library is quiet by default.

### Changed (behavior)
- **Legacy output is hidden by default** (`set_molass_options(quiet=True)` is the new default, #398).
  `upgrade`, `get_rigorous_initparams`, `get_rigorous_param_count`, `rebuild_decomposition_from_recipe`,
  `try_fast_rg_curve` and the rigorous setup discard the printed output of the legacy code. To see it: `debug=True`
  on the call, or `set_molass_options(quiet=False)`. A failing call carries the last lines of what was hidden as a note on
  its exception (`__notes__`). Warnings meant for the user (molass's own `UserWarning`) are still shown.
- **`Decomposition.score()` of a result loaded from a rigorous job evaluates the job's stored parameters** (#394),
  so `score().fv` agrees with `result.fv` (on Q4: -1.5403 instead of -1.4524). `use_stored_params=False` gives the
  old behavior (the parameters derived from the loaded curves); stored parameters of the wrong length raise `ValueError`.
- **Warnings raised in the rigorous setup are no longer swallowed** (#404): code that ran silently may now show a
  `UserWarning` (for instance the Pattern A notice of `score()` on corrected data). Numerical `RuntimeWarning` /
  `OptimizeWarning` of the legacy code stay hidden.
- `optimize_rigorously(num_jobs>1, seed_params=...)`: only round 0 starts from the seed; later rounds continue from the best
  parameters (before they restarted from the seed) (#396).
- `importlib.reload` of molass modules happens only with `debug=True` (#402). Monkeypatches in tests and notebooks now survive.
- Progress bars are off by default when the output is not a terminal (#388).
- Simulated `Sample4Like` data (`molass.Testing.simulate_sample4_like`) take their noise from the Sedlak (2017) error
  model instead of measured-error tables, so the generated data differ from 1.2.4 (#391).

### Added
- `molass.fork_analysis(source_folder, new_folder, model=None, seed='auto', match_curves=False, dry_run=False, ...)`
  continues an analysis in a new folder, under another model (`'sdm'`, `'edm'`, `'lkm'`, `'grm'`) or the same one, seeded
  from the best result (#396). `recipe.json` of the new folder records `forked_from`, `seeded_from`, `seed_params`.
  `dry_run=True` returns a `ForkPlan` (`launch()`, `score()`) without starting anything; `fork_source()` and `info=` fork from a
  decomposition you already hold without rebuilding it.
  ```python
  run = molass.fork_analysis("Q4/analysis-EGH", "Q4/analysis-GRM", model="grm", match_curves=True,
                             async_=True, monitor=False)
  molass.analysis_status("Q4/analysis-GRM").start_fv      # the objective value of the seed
  ```
- `Decomposition.upgrade(model, match_curves=True)` (GRM, LKM) fits the new components to the source curves so the new
  model starts near the source solution; the docstring now says what `upgrade()` carries over and what it does not (#395).
- `JobInfo.first_fv`, `AnalysisStatus.start_fv`, `seconds_per_callback`; the run manifest (`RUN_MANIFEST.json`) is kept current
  from inside the optimizer subprocess and its phase advances to `optimizing`; `live_status()` shows the progress (#397).
- `progress_cb(stage, fraction)` on `rebuild_decomposition_from_recipe`, `load_analysis`, `load_analysis_session`,
  `plan_fork`, `fork_analysis`: loading takes minutes on large data (#401). `molass.analysis_status(folder)` and
  `load_analysis(folder, light=True)` read the folder in seconds without the rebuild.
- `SecSaxsData.start_rg_curve_process()`: the Rg curve in a child process with live progress, no GIL competition with a GUI
  thread (#400); `molass.Global.ArrayBundle` and `XrData` / `RgCurve` `to_bundle` / `from_bundle`: named arrays for
  another process over pickle, disk or shared memory (#399).
- `Decomposition.get_residuals()`, `get_residual_report()`: residual against the measured data with Durbin-Watson and
  Shannon-limited AIC (#392).
- `molass.SAXS.ErrorModel.sedlak_sigma`, `add_sedlak_noise` (#390); `molass.Testing.simulate_tiny` for the whole chain in
  seconds (#387); did-you-mean hints on `XrComponent` / `UvComponent` (`get_rg` -> `compute_rg`, ...) (#385).
- `molass.Global.Quiet.quiet_legacy(debug)` and the thread-safety notes of `score()`, `load_rigorous_result`, `get_rg_curve()`
  (#403): `score()` builds an optimizer through code that touches matplotlib and must run on the main thread of a GUI
  application; `get_rg_curve()` may run on a worker thread or in a child process.
- `MOLASS_SETTINGS_NAME` (environment variable) keeps parallel runs from sharing a settings folder (needs molass_legacy 1.7.3) (#393).

### Fixed
- Trimming keeps all q-points when no wide-angle limit is found instead of failing (#387).
- `update_run_manifest` no longer wipes a manifest that it cannot read for a moment (concurrent write on Windows) (#396).

### Requires
`molass_legacy>=1.7.3`, Python 3.12 to 3.14. `molass_gui` 0.7.0 needs this version (with an older molass it hides its fork button and
computes the Rg curve in a thread, which slows the drawing meanwhile).

## 1.2.4 (2026-11-11)
- **Changed:** `quick_decomposition(ranks=[...])` is applied; before it was accepted and silently ignored; a list of the wrong
  length raises `ValueError` (#380).
- **Added:** `get_confirmed_peaks()` and `recommend_decomposition_options(confirm_with_uv=...)` (#382); concentration-free
  volume-of-correlation mass `Component.get_volume_mass`, `SecSaxsData.get_volume_mass_curve`, default q cut 0.3 (#381);
  `Component.get_xy`, `xr_peakpositions` as a list, documented `plot_compact` axes (#383); mapping-quality and implausible-Rg
  warnings (#371, #372); `Species(shape=...)` and `continuum_species` (#373); folded/unfolded form factors and
  `simulate_ssd` instrument options (#379); Kratky curves without the shape library, `molass.set_progress`, Rg-curve disk cache,
  `version_info` (#374-#378).
- **Requires:** `molass_legacy>=1.7.2`.

## 1.2.3 (2026-11-07)
- **Added:** `Decomposition.get_continuity_report()` and `ContinuityReport.plot()` (#370).
- **Fixed:** EDM `b = 0` for components that may not front in the quick stage (`tailing_b` option, #349); the sub-frame peak core
  is guarded against a larger neighbouring peak (#368); analysis summary and freeze, Rg-curve cache, shape-match API,
  `RgCurve.reliable`, notice of changed defaults (#354, #359-#363).

## 1.2.2 (2026-10-30)
- **Changed:** Trimming keeps the low-q points by default (`small_angle_limit`, #342). Fronting only where the quick EGH fit
  shows it: `fronting=` option, recipe key `fronting`, EGH tau and EDM b bounds (#350). `load_analysis_session` loads the best job,
  not the latest (#343). No module reload by default (#347). Interparticle detection threshold 0.95 (#342).
- **Added:** `molass.load_analysis` (#344), `molass.analysis_status` and `diagnose()` (#352, #353), `Component.skewness`
  (#355), `optimize_rigorously(note=...)` (#357), `molass.Homogeneity` (#323-#330), `NoCompletedJobError` (#336),
  `RunInfo.is_done` / `wait_until_done`, `load_best_rigorous_result`, did-you-mean `AttributeError`, `molass.Testing.simulate_ssd`
  (#333-#340), Mapping vocabulary (`Mapping.slope`, `xr_to_uv`, ...) (#331), `RgCurve.i0s` (#322),
  `molass.SEC.Models.EdmFunction.edm_curve` (#356).
- **Requires:** `molass_legacy>=1.7.2`.
