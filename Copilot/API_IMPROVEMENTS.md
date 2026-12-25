# API Improvement Proposals

**Source**: Friction points identified during AI-assisted research in `molass-researcher` (Experiment 01, March 6, 2026)  
**Context**: Running MOLASS on 6 SEC-SAXS datasets in a Jupyter notebook workflow, comparing original vs pre-averaged data. The issues below caused code failures or workarounds during that work.

**Open: #498** — Evaluate whether the opt-in A-or-B composition-change diagnostic should be enabled by default after further baseline and window validation.

---

## 1. `get_rgs()` should not return `None` silently

**Current behaviour**: When Guinier fitting fails for a component (e.g. because the component is a noise artifact from forced `num_components`), `get_rgs()` returns `None` in the list for that position.

**Problem**: This silently breaks all downstream numeric code. Example crash:
```python
for rg in decomp.get_rgs():
    print(f"Rg = {rg:.2f} Å")   # TypeError if rg is None
```
The failure mode is a `TypeError` at the format string, with no contextual message about which component failed or why.

**Recommendations** (in order of preference):
- Return `float('nan')` instead of `None` — composable with numpy math, and `math.isnan(rg)` is an explicit guard
- OR raise a named exception with context: `GuinierFailedError(component=2, reason="not enough valid data points")`
- OR add a companion `get_rg_flags()` → `["ok", "failed", "failed"]` so callers can inspect quality without try/except

**Workaround used**:
```python
rg_str = f"{rg:.2f}" if rg is not None else "N/A (Guinier failed)"
```

---

## 2. `plot_components()` is not axis-injectable

**Current behaviour**: `plot_components()` always creates its own `plt.figure()` internally. Calling `plt.sca(ax)` before it has no effect.

**Problem**: Cannot be embedded in a subplot grid. Any attempt to build a multi-panel figure with `plt.subplots()` and then call `plot_components()` into a specific axis silently produces a separate floating figure (and a blank subplot).

**Recommendation**: Add optional `fig=None` / `axes=None` parameters following the standard matplotlib convention:
```python
def plot_components(self, title=None, fig=None, axes=None):
    if fig is None:
        fig, axes = plt.subplots(...)
    # draw into provided axes
```

**Workaround used**: Called `plot_components()` standalone for each dataset and saved each figure individually, rather than composing a comparison grid.

---

## 3. No q-grid alignment utility

**Current behaviour**: `get_xr_matrices()` returns `P` with shape `(n_q, n_components)`, where `n_q` differs between datasets because trimming leaves different numbers of q-points. There is no built-in way to compare P(q) profiles across datasets.

**Problem**: `scipy.stats.pearsonr(P_a, P_b)` raises a `ValueError` when the arrays have different lengths (e.g. 966 vs 963 points). This is a routine need whenever comparing two decompositions.

**Recommendation**: Add a utility to project a scattering profile onto a target q-grid:
```python
decomp.P_at(q_target)   # interpolated P(q) array at given q values
# or
molass.align_decompositions(decomp_a, decomp_b)  # returns both P arrays on common grid
```

**Workaround used**:
```python
q_common = np.linspace(max(q_a[0], q_b[0]), min(q_a[-1], q_b[-1]), 500)
P_a_interp = np.interp(q_common, q_a, P_a[:, 0])
P_b_interp = np.interp(q_common, q_b, P_b[:, 0])
r, _ = pearsonr(P_a_interp, P_b_interp)
```

---

## 4. No component reliability indicator for forced decompositions

**Current behaviour**: `quick_decomposition(num_components=N)` forces exactly N components regardless of data quality. There is no returned quality metric to distinguish real from spurious components.

**Problem**: When `num_components` is forced higher than the data supports, the extra components are noise artifacts. There is currently no programmatic way to detect this — the only signal is `get_rgs()` returning `None` (see issue 1), but even then, components with a valid Guinier fit may still be physically spurious.

**Recommendation**: Add a per-component reliability flag or score:
```python
decomp.is_component_reliable(i)   # bool
decomp.component_quality_scores() # list of floats, e.g. SNR or residual fraction
```

**Workaround used**: Manual inspection of Rg values — if all components have similar Rg (e.g. all ≈ 32 Å) the decomposition is flagged as physically implausible.

---

## 5. Return shape documentation is missing

**Current behaviour**: The docstrings for `get_xr_matrices()`, `get_xr_components()`, `get_rgs()`, `get_proportions()` do not document array shapes or units.

**Problem**: Key facts like "P has shape `(n_q, n_components)`", "C has shape `(n_components, n_frames)`", "Rg is in Ångströms" had to be discovered by inspection or trial and error during AI-assisted work. An AI assistant cannot inspect objects interactively the way a human at a REPL can, so missing docstrings have a higher cost in agentic workflows than in human-only workflows.

**Recommendation**: Add numpy-doc style docstrings with explicit shape annotations:
```python
def get_xr_matrices(self):
    """
    Returns
    -------
    M : ndarray, shape (n_q, n_frames)
        Measured scattering matrix.
    C : ndarray, shape (n_components, n_frames)
        Elution curves per component.
    P : ndarray, shape (n_q, n_components)
        Scattering profiles per component (columns).
    Pe : ndarray, shape (n_q, n_components)
        Estimated errors on P.
    """
```

---

## Summary

| # | Issue | Severity | Fix complexity |
|---|-------|----------|----------------|
| 1 | `get_rgs()` returns `None` silently | High — causes runtime crashes | Low |
| 2 | `plot_components()` not axis-injectable | Medium — forces awkward workflow | Medium |
| 3 | No q-grid alignment utility | Medium — common need, manual workaround | Low |
| 4 | No component reliability indicator | Medium — forced decompositions produce silent garbage | Medium |
| 5 | Missing shape/unit docstrings | Low (human) / High (AI-assisted) — slow to discover | Low |

---

## Follow-through After Implementation

Once the fixes above are implemented:

1. **Bump version** (0.8.2 → 0.8.3 or appropriate) before releasing, so that downstream experiment notebooks can record which molass version produced each result. This is important for reproducibility — `molass-researcher` experiment logs reference molass by version.

---

## GitHub Issue Status

**Last verified**: March 11, 2026

| # | GitHub Issue | Title | Status |
|---|-------------|-------|--------|
| — | [#15](https://github.com/biosaxs-dev/molass-library/issues/15) | Add `wavelengths` and `frames` aliases to `UvData` | ✅ Done (closed) |
| 1 | [#8](https://github.com/biosaxs-dev/molass-library/issues/8) | `get_rgs()` returns `None` silently | ✅ Done (closed) |
| 2 | [#9](https://github.com/biosaxs-dev/molass-library/issues/9) | `plot_components()` not axis-injectable | ✅ Done (closed) |
| 3 | [#10](https://github.com/biosaxs-dev/molass-library/issues/10) | No q-grid alignment utility | ✅ Done (closed) |
| 4 | [#11](https://github.com/biosaxs-dev/molass-library/issues/11) | No component reliability indicator | ✅ Done (closed) |
| 5 | [#12](https://github.com/biosaxs-dev/molass-library/issues/12) | Missing shape/unit docstrings | ✅ Done (closed) |
| — | [#13](https://github.com/biosaxs-dev/molass-library/issues/13) | ComponentCurve.y, trimmed_copy(nsigmas=), auto-mapping (v0.8.4) | ✅ Done (closed) |
| — | [#14](https://github.com/biosaxs-dev/molass-library/issues/14) | SecSaxsData non-standard data support | ✅ Done (closed) |

### Newly filed (March 10, 2026)

Discovered during Experiment 01f (March 9, 2026):

| GitHub Issue | Description | Status |
|-------------|-------------|--------|
| [#16](https://github.com/biosaxs-dev/molass-library/issues/16) | `.data` alias for `.M` in `SsMatrixData` | ✅ Done (closed) |
| [#17](https://github.com/biosaxs-dev/molass-library/issues/17) | Informative `__repr__` for `SsMatrixData` and `UvData` | ✅ Done (closed) |
| [#18](https://github.com/biosaxs-dev/molass-library/issues/18) | Document `simple_plot_3d` ax parameter and caller responsibilities | ✅ Done (closed) |
| [#19](https://github.com/biosaxs-dev/molass-library/issues/19) | Add `uv.wavelength_range` property to `UvData` | ✅ Done (closed) |
| [#20](https://github.com/biosaxs-dev/molass-library/issues/20) | Add `decomp.get_rg_curve()` to `Decomposition` (returns `RgCurve`) | ✅ Done (closed) |

### Newly filed (March 11, 2026)

Discovered during Experiment 01g (March 2026):

| GitHub Issue | Description | Status |
|-------------|-------------|--------|
| [#21](https://github.com/biosaxs-dev/molass-library/issues/21) | `RgCurve.x` should carry original frame numbers, not column indices | ✅ Done (closed) |
| [#22](https://github.com/biosaxs-dev/molass-library/issues/22) | `RgCurve.y` should be float array with `nan`, not object array with `None` | ✅ Done (closed) |

### Newly filed (April 23, 2026)

Discovered during Experiment 13h (rigorous optimization, UltraNest):

| GitHub Issue | Description | Status |
|-------------|-------------|--------|
| [#123](https://github.com/biosaxs-dev/molass-library/issues/123) | Add `RunInfo.check_progress()` for mid-run progress monitoring | ✅ Done (closed) |
| [#124](https://github.com/biosaxs-dev/molass-library/issues/124) | Add `write_snapshot` to `check_progress`; add `RunInfo.load_progress_snapshot()` | ✅ Done (closed) |
| [#125](https://github.com/biosaxs-dev/molass-library/issues/125) | Document `RunInfo` attributes; add `work_folder`/`in_process_result` to constructor; remove monkey-patches | ✅ Done (closed) |

### Newly filed (April 26, 2026)

Discovered while validating Phase 3 split-architecture (in-process vs subprocess) on Experiment 13h:

| GitHub Issue | Description | Status |
|-------------|-------------|--------|
| [#131](https://github.com/biosaxs-dev/molass-library/issues/131) | (duplicate of #132) | ✅ Closed as dup |
| [#132](https://github.com/biosaxs-dev/molass-library/issues/132) | `work_folder` consistency between in-process and subprocess paths | ⏳ Open |
| [#133](https://github.com/biosaxs-dev/molass-library/issues/133) | `RunInfo.live_status()`: one-call progress dict for in-flight runs | ✅ Done (closed) |

Related infrastructure shipped alongside #133:

| Component | Where | Purpose |
|-----------|-------|---------|
| `RunRegistry` (`read_manifest`, `locate_recent_runs`, `write_run_manifest`, `update_run_manifest`) | `molass.Rigorous` | Disk-side `RUN_MANIFEST.json` breadcrumbs in both `analysis_folder` and `work_folder` |

### Newly filed (September 9, 2026)

Discovered while reviewing paper-1.tex (molass-papers) for a "CEDM" wording removal:

| GitHub Issue | Description | Status |
|-------------|-------------|--------|
| [#262](https://github.com/biosaxs-dev/molass-library/issues/262) | `ModelFactory.create_model()` only defaulted `shared_column=True` for `'cedm'`, not `'edm'`, even though the real default (in `EdmOptimizer`/`EdmEstimatorImpl`) already treats both identically — the asymmetry falsely implied the two model names still diverge in behavior | ✅ Done (closed) |

| `ComparisonResult.live_status()` | `molass.Rigorous.ComparePaths` | Convenience wrapper over the per-path `RunInfo.live_status()` |
| `aicKernelEval` tool | [ai-context-vscode](https://github.com/freesemt/ai-context-vscode) v0.3.0 | External-observer access to live kernel state — composes with `live_status()` for one-tool-call run probes |

Discovered while debugging `in_process=False` in molass-researcher experiment 16b:

| GitHub Issue | Description | Status |
|-------------|-------------|--------|
| [#159](https://github.com/biosaxs-dev/molass-library/issues/159) | Auto-degrade `progress='dashboard'` when `in_process=False` instead of raising `ValueError` | ✅ Done (bdb8697) |

2. **Simplify `molass-researcher` 01c workarounds** — the notebook `experiments/01_shimizu_averaging/01c_comparison_analysis.ipynb` previously contained manual workarounds for issues #1 and #3. Now that fixes are in place, consider revisiting `01c` to replace workarounds with the cleaner API calls. This is optional (the workarounds work), but it keeps the research notebook idiomatic.

### Newly filed (September 16, 2026)

Discovered during new-dataset triage (EcoCas3 / Plk1, Sept 14) and the Guinier `RgEstimator` investigation (molass-researcher #38, Sept 16):

| GitHub Issue | Description | Status |
|-------------|-------------|--------|
| [#274](https://github.com/biosaxs-dev/molass-library/issues/274) | Guinier `RgEstimator`: large-particle qRg rejection, spurious noise fits, and window-selection bias (filed retroactively -- fix already implemented) | ✅ Done (closed) |
| [#267](https://github.com/biosaxs-dev/molass-library/issues/267) | `MappingInfo.plot_diagnostics()` — one-call XR/UV peak-matching visualization | ✅ Done (closed) |
| [#268](https://github.com/biosaxs-dev/molass-library/issues/268) | Log the degenerate-component fallback in `Decompose/Partner.py` | ✅ Done (closed) |
| [#269](https://github.com/biosaxs-dev/molass-library/issues/269) | `RgEstimator` should set explicit `None` sentinels instead of relying on `AttributeError` | ✅ Done (closed) |
| [#272](https://github.com/biosaxs-dev/molass-library/issues/272) | `RgCurveUtils` should use `RgEstimator` instead of bare `SimpleGuinier` | ✅ Done (closed) |
| [#273](https://github.com/biosaxs-dev/molass-library/issues/273) | Surface `rg_source`/`score`/`saturated` in `component_quality_scores()`/`diagnose()` | ✅ Done (closed) |
| [molass-legacy#99](https://github.com/biosaxs-dev/molass-legacy/issues/99) | Name and document `evaluate_interval`'s candidate-count search throttle | ✅ Done (closed) |
| [molass-legacy#100](https://github.com/biosaxs-dev/molass-legacy/issues/100) | Allow `evaluate_interval`'s candidate-count throttle to be parameterized | ✅ Done (closed) |
| [molass-legacy#101](https://github.com/biosaxs-dev/molass-legacy/issues/101) | Add docstrings to `make_cadidate_pairs`/`evaluate_interval`/`guinier_interval` | ✅ Done (closed) |

**#272/#273 details**: `RgCurveUtils.compute_rgcurve_info()`/`compute_rg_curve_from_arrays()` now
construct `RgEstimator` instead of bare `SimpleGuinier` — verified this recovers all 8/1233 `NaN`
frames on the real `Y17AH20N` dataset via the actual `SecSaxsData.get_rg_curve()` call (not just
a notebook replica). `component_quality_scores()` now hard-gates on `RgEstimator.saturated` (a
saturated fallback Rg is a finite number, not `nan`, so the old `isnan` gate alone missed it) and
discounts non-`'legacy'`/`'legacy_relaxed'` `rg_source` values by a fixed confidence factor
(`_RG_SOURCE_CONFIDENCE`), best-effort via `decomp.get_guinier_objects()` with a safe fallback to
unchanged behavior if unavailable.

**#100 details**: `SimpleGuinier.evaluate_interval`/`guinier_interval` (molass-legacy) now accept
`max_candidates` (default `MAX_INTERVAL_CANDIDATES=4`, preserving existing behavior exactly);
`RgEstimator._try_relaxed_legacy` calls `guinier_interval(max_candidates=None)` directly instead
of maintaining a ~40-line verbatim duplicate of the sweep logic.

### Newly filed (October 2, 2026)

Discovered while debugging a GUI-exported "restored session" notebook in `molass-researcher`
(`RunInfo.reconnect()` followed by `decomp.plot_components()` silently showing the
pre-optimization decomposition instead of the restored best result):

| GitHub Issue | Description | Status |
|-------------|-------------|--------|
| [#290](https://github.com/biosaxs-dev/molass-library/issues/290) | `RunInfo.reconnect()` leaves no documented path to a plottable, optimized `Decomposition`; `get_current_decomposition()` depends on a possibly-stale global legacy setting and disagrees with `score()` on which job is "current"; `reconnect()` docstring has a duplicate `load_best` entry | ✅ Done (closed) |
| [#314](https://github.com/biosaxs-dev/molass-library/issues/314) | Shape-match window is a module constant bound at definition time; no per-call `qrg_window` | ✅ Done (closed) |
| [#315](https://github.com/biosaxs-dev/molass-library/issues/315) | No public way to match a bare Kratky curve (`match_kratky_curve`) | ✅ Done (closed) |
| [#316](https://github.com/biosaxs-dev/molass-library/issues/316) | `kratky_descriptors` returned `None` without an interior peak; now same keys + `has_peak` | ✅ Done (closed) |
| [#317](https://github.com/biosaxs-dev/molass-library/issues/317) | Shape-match ergonomics: `ShapeMatchResult.best_shape`, relative vs raw score docs, form-factor signature table | ✅ Done (closed) |
| [#318](https://github.com/biosaxs-dev/molass-library/issues/318) | No reader for DENSS component result files (`molass.SAXS.DenssResult`) | ✅ Done (closed) |
| [#322](https://github.com/biosaxs-dev/molass-library/issues/322) | `RgCurve.i0s` / `i0_errors` next to `.rgs` (per-frame Guinier I(0)) | ✅ Done (closed) |
| [#323](https://github.com/biosaxs-dev/molass-library/issues/323) | Homogeneity composing API `molass.Homogeneity`: concentration proxies, `ProxyRatio`, flatness statistics, `independent_axes` | ✅ Done (closed) |
| [#324](https://github.com/biosaxs-dev/molass-library/issues/324) | `Flatness.curvature` / `tilt_quad` (separates a mapping error, a tilt, from a concentration effect, a curvature) | ✅ Done (closed) |
| [#325](https://github.com/biosaxs-dev/molass-library/issues/325) | Composed API `SecSaxsData.homogeneity()` with `HomogeneityResult` (summary, plot, shifted, reselect); GUI dialog follows in molass-gui | ✅ Done (closed) |
| [#327](https://github.com/biosaxs-dev/molass-library/issues/327) | Homogeneity with a given or optimized mapping: `homogeneity(mapping=...)`, `Decomposition.get_uv_mapping()` / `.homogeneity()`, `mapping_shift()` | ✅ Done (closed) |
| [#321](https://github.com/biosaxs-dev/molass-library/issues/321) | `quick_decomposition` warns when it returns fewer components than `num_components` and when a component has a non-positive/negligible area share (`warn_on_suspicious_components`) | ✅ Done (closed) |
| [#328](https://github.com/biosaxs-dev/molass-library/issues/328) | `estimate_mapping()` fits through sub-frame peak positions (`SimpleMapper.refine_peak_position`, core centroid) instead of integer apexes: simulated mapping error 0.63 → 0.05 XR frames rms; resolution documented | ✅ Done (closed) |
| [#331](https://github.com/biosaxs-dev/molass-library/issues/331) | `Mapping` gets `slope`/`intercept`/`xr_to_uv`/`uv_to_xr`; `Decomposition.estimated_mapping` / `optimized_mapping` added; `Decomposition.mapping` (the estimate) warns when the UV curves use a different, optimized mapping | ✅ Done (closed) |
| [#332](https://github.com/biosaxs-dev/molass-library/issues/332) | `RgCurve.__repr__` summarizes frame count/range, gaps, finite Rg count and I(0) availability (restored curves cover part of the frames and carry no I(0)) | ✅ Done (closed) |

### Newly filed (October 26, 2026)

AI-friendliness assessment after the homogeneity work (molass-researcher experiments 50e-50g); #331 and #332 are listed above, the rest were implemented together (October 27, 2026):

| GitHub Issue | Class | Description | Status |
|-------------|-------|-------------|--------|
| [#333](https://github.com/biosaxs-dev/molass-library/issues/333) | Naming | `MappingInfo.xr_peak_frames` / `uv_peak_frames` next to the index arrays `xr_peaks` / `uv_peaks`; index-versus-frame conventions documented in the `SsMatrixData` docstring | ✅ Done |
| [#334](https://github.com/biosaxs-dev/molass-library/issues/334) | Workflow | Second `optimize_rigorously(in_process=True)` in one process: a leftover `temp_in_folder` in the legacy settings no longer breaks it; clear `RuntimeError` when trimming info is missing and nothing was exported | ✅ Done |
| [#335](https://github.com/biosaxs-dev/molass-library/issues/335) | Naming / Workflow | `RunInfo.wait_until_done(timeout=None)` / `RunInfo.is_done`: one meaning for all run kinds | ✅ Done |
| [#336](https://github.com/biosaxs-dev/molass-library/issues/336) | Navigation | `load_best_rigorous_result(decomp, analysis_folder, ...)` and `load_rigorous_result(..., jobid='best')`, with `fv`/`sv` attached; `NoCompletedJobError` (a `FileNotFoundError`) for "no result yet"; the four molass-gui dialogs use it through `molass_gui/best_result.py` | ✅ Done |
| [#337](https://github.com/biosaxs-dev/molass-library/issues/337) | Interpretability | `MappingInfo.resolution_frames`: noise-propagated uncertainty of the mapping in XR frames (see #328) | ✅ Done |
| [#338](https://github.com/biosaxs-dev/molass-library/issues/338) | Naming | `DidYouMeanMixin`: close names and aliases in the `AttributeError` of `XrData`, `UvData`, `SecSaxsData`, `Decomposition`, `Curve`/`RgCurve` | ✅ Done |
| [#339](https://github.com/biosaxs-dev/molass-library/issues/339) | Workflow | Library log messages and progress bars go to stdout (`Global/LogSetup.py`, `Global/Tqdm.py`); stderr kept for errors; no more PowerShell `NativeCommandError` for a successful run (cf. #256) | ✅ Done |
| [#340](https://github.com/biosaxs-dev/molass-library/issues/340) | Navigation | `molass.Testing.simulate_ssd(species, uv_late, noise, seed, ...)` and `Species`, with `ssd.simulation_truth` | ✅ Done |
| [#341](https://github.com/biosaxs-dev/molass-library/issues/341) | Robustness | EDM non-finite objective: `conformance_score` returns NaN for non-finite moments (no more `DLASCL` console messages), `Edm.edm_func` skips frames before `t0`; the EDM search stall is open | 🔶 Partly done |
| [#342](https://github.com/biosaxs-dev/molass-library/issues/342) | Data trimming | Default trimming hid the interparticle correction (cut the lowest-q points): `small_angle_limit` ('extended' legacy default / 'guinier' / 'none', global option and `trimmed_copy` argument), `trimmed_copy(xr_qr=...)`, recipe records `xr_qr` (old recipes rebuild with 'guinier'), `TrimmingInfo.small_angle_limit`, GUI: angular range shown, advanced low-q trimming choice, rank-2 hint; interparticle detection threshold 0.95 | ✅ Done |
| [#343](https://github.com/biosaxs-dev/molass-library/issues/343) | Correctness | `load_analysis_session`: docstring says best result, code loads the latest job | ✅ Done |
| [#344](https://github.com/biosaxs-dev/molass-library/issues/344) | Navigation | One discoverable call to open an analysis folder (best result, SV, jobs, recipe): `molass.load_analysis(folder)` returns an `AnalysisInfo` | ✅ Done |
| [#345](https://github.com/biosaxs-dev/molass-library/issues/345) | Workflow | `RUN_MANIFEST.json` status/phase go stale: `refresh_run_manifest()` derives them from the subprocess pid and the job files (`read_manifest(refresh=True)`, `locate_recent_runs`, `live_status()`) | ✅ Done |
| [#346](https://github.com/biosaxs-dev/molass-library/issues/346) | Workflow | `live_status()`: rejected (non-finite) iterations and stalled jobs (`n_jobs`, `n_entries`, `n_nonfinite`, `stalled_jobs`; `JobInfo.n_nonfinite`); shown in the molass-gui rigorous view header | ✅ Done |
| [#347](https://github.com/biosaxs-dev/molass-library/issues/347) | Naming / defaults | `get_usable_qrange_impl(debug=True)` default; `XrComponent.icurve`/`jcurve` always `None` (and `get_jcurve()` was broken) | ✅ Done |
| [#348](https://github.com/biosaxs-dev/molass-library/issues/348) | Portability | recipe/analysis folder stores the absolute data path: `recipe.json` records `dataset`, `rebuild_decomposition_from_recipe` / `load_analysis_session` / `load_analysis` take `in_folder=`, stale bundled-sample paths resolve through `molass_data` | ✅ Done |
| [#349](https://github.com/biosaxs-dev/molass-library/issues/349) | Robustness | EDM b policy: the EGH-derived `suggest_edm_bounds_from_egh` bounds never reached the optimizer (dead code removed, docs corrected). New `tailing_b='zero'` (default) / `'free'` option of `upgrade('EDM')`: components that may not front (see #350) get b = 0 in the quick EDM stage (both passes). Residual of the summed curves vs the former b >= 0 range (post-#350, bundled samples): SAMPLE1 5.65 vs 27.09 %, SAMPLE2 11.50 vs 21.75 %, SAMPLE3 3.09 vs 2.94 %, SAMPLE4 7.28 vs 7.83 %, SAMPLE5 17.54 vs 17.10 %. The rigorous stage is unchanged (b >= 0, starts at b = 0); its b = 0 refit on the Q1 case is still to be run | 🔶 Done for the quick stage, rigorous check open |
| [#350](https://github.com/biosaxs-dev/molass-library/issues/350) | Robustness | Fronting (EGH tau < 0, EDM b < 0) allowed in the rigorous stage only for components whose quick EGH fit shows it (`FrontingPolicy`, `tau/sigma < -0.05`); `fronting='auto'/'allow'/'forbid'` on `optimize_rigorously` and `upgrade('EDM')`, recorded in `recipe.json` (`fronting`, absent = former bounds), EGH tau and EDM b bounds follow it, the quick EDM stage too; shown by `load_analysis(...).summary()` and the molass-gui rigorous view | 🔶 Done, to be confirmed on the Q1/Q2 reruns |
| [#351](https://github.com/biosaxs-dev/molass-library/issues/351) | Robustness | Rigorous BH stalls on the EDM Q1 case (a and b stuck at their lower bounds, wandering steps, best = first step of each job); DE reaches fv -1.68 against -1.38. No root cause demonstrated (the issue lists untested ideas; best = first step is a normal converged-BH sign, see #353); needs a BH vs DE rerun on the Q1 data | ⏳ Open (needs experiment) |
| [#352](https://github.com/biosaxs-dev/molass-library/issues/352) | Performance | Fast analysis status that does not rebuild the decomposition: `molass.analysis_status(folder)` (also `load_analysis(folder, light=True)`) reads the manifest, recipe and `callback.txt` only (38 real folders in 11 s) | ✅ Done |
| [#353](https://github.com/biosaxs-dev/molass-library/issues/353) | Diagnostics | `AnalysisStatus.diagnose()` (also on `AnalysisInfo`, printed by `summary()`): best = start, trailing jobs without improvement, non-finite fraction, recipe without `fronting`, parameters on a bound (when `bounds.txt` exists). "Best entry = first step of the job" is not reported: it is the normal sign of a converged BH job | ✅ Done |
| [#354](https://github.com/biosaxs-dev/molass-library/issues/354) | Workflow | `AnalysisInfo.to_summary_dict(include=('curves','kratky','rgcurve'))` / `freeze(path)` (strict JSON, atomic write): recipe, jobs, components (params, area fraction, Rg, I(0), score, skewness), optional sampled curves with moments, Kratky inputs + shape match, data/model Rg curves | ✅ Done |
| [#359](https://github.com/biosaxs-dev/molass-library/issues/359) | Performance | `Decomposition.get_rg_curve(refresh=False)` persists the Rg curve in `optimized/cache/rgcurve.npz` for `load_analysis` folders, keyed by XR data hash, trimming and molass version; mismatch falls back to computing | ✅ Done |
| [#360](https://github.com/biosaxs-dev/molass-library/issues/360) | Performance | Memoised shape library, interpolated reference curves (10^4 four-component matches in about 5 min), `match_kratky_curves(q, P, rgs, i0s)`, `shapes=` injection, `ShapeMatchResult.to_dict()` / `from_dict()` | ✅ Done |
| [#361](https://github.com/biosaxs-dev/molass-library/issues/361) | Navigation | `RgCurve.reliable(score_min, intensity, intensity_frac)`, documented score semantics per estimator (`score_source`), 100 Å sentinel excluded. `RgCurve.noise()` (optional) not added | ✅ Done |
| [#362](https://github.com/biosaxs-dev/molass-library/issues/362) | Diagnostics | `AnalysisStatus.changed_defaults()` (in `diagnose()`, `summary()` and the summary dict): notice for recipes older than 1.2.1 that record no trimming range. Table is small, extend with future default changes; `defaults='as_recorded'` not added (old recipes already rebuild with 'guinier') | 🔶 Done, notice only |
| [#363](https://github.com/biosaxs-dev/molass-library/issues/363) | Documentation | `docs/after_analysis.rst` cookbook, `AnalysisInfo.describe()`, cross-references from `Curve.get_moment` and `RgCurve`; cookbook calls exercised in `test_155_analysis_summary_354.py` | ✅ Done |
| [#370](https://github.com/biosaxs-dev/molass-library/issues/370) | Interpretability | `Decomposition.get_continuity_report(**thresholds)` / `molass.Continuity`: Route A (deterministic) only: Rg drop in noise units (`power`), plateau excess and plateaus of the data Rg curve, Kratky separation, ordering (from 4 components), verdict `discrete` / `no evidence for distinct species` / `undetermined`, never "continuum"; array-level indicators reusable; cookbook section in `docs/after_analysis.rst`; tests `test_114_continuity_report_370.py`, `test_030_continuity_benchmark_370.py` (51r-type benchmark). Route B (per-dataset digital twin, AI on demand) is recorded in the issue and not implemented | ✅ Implemented (issue left open) |
| [#374](https://github.com/biosaxs-dev/molass-library/issues/374) | Performance | `Decomposition.get_kratky_curves()` / `ShapeMatch.kratky_curves_of()` (Kratky curves without the shape library); `get_continuity_report(shapes=None)` adds best shapes only when the shape match is cached (`shapes=True` computes it); the library's reference curves (about 30 s) are cached on disk keyed by shapes, grid and form-factor source, with a one-line notice on first build. Default report 40 s -> 1.8 s | ✅ Done |
| [#375](https://github.com/biosaxs-dev/molass-library/issues/375) | Workflow friction | `molass.set_progress(False)` / `get_progress()` and `MOLASS_PROGRESS=0` silence all progress bars (`molass.Global.Tqdm`) | ✅ Done |
| [#388](https://github.com/biosaxs-dev/molass-library/issues/388) | Workflow friction | Progress bars default to off when the output is not a terminal and not a Jupyter kernel (`Global.Tqdm`); `set_progress(True)` / `MOLASS_PROGRESS=1` force them on, `set_progress(None)` restores the default; test `test_020_progress_switch_375.py`. The per-step one-line log of the proposal is not added | ✅ Done |
| [#393](https://github.com/biosaxs-dev/molass-library/issues/393) | Workflow friction | The settings folder name comes from molass-legacy `BasicUtils.exe_name()`; the environment variable `MOLASS_SETTINGS_NAME` overrides the script name there (default unchanged) | ✅ Done in molass-legacy (needs a molass-legacy release) |
| [#392](https://github.com/biosaxs-dev/molass-library/issues/392) | Interpretability | `Decomposition.get_residuals(error_weighted=True)` (residual of the measured matrix, P solved against it, in units of the stated error) and `get_residual_report(dmax=None)` -> `ResidualReport` (chi2, Durbin-Watson along q and along the elution, Shannon-limited AIC, `delta_aic`, `aic_all_points` for contrast; `molass.LowRank.ResidualReport`); same numbers as experiment 58c on the tiny fixture. Notes on scale-free DW, the DW plateau of measured data along q and the oversampling paradox in the docstrings and `docs/after_analysis.rst`. Validated on simulated data only; `dmax` defaults to 3.5 x the largest component Rg (flagged `dmax_assumed`). Tests `test_116_residual_report_392.py` | ✅ Done (real-data validation pending) |
| [#387](https://github.com/biosaxs-dev/molass-library/issues/387) | Testing | `molass.Testing.simulate_tiny(noise, seed)`: two species (Rg 40 / 25 A, frames 25 / 55) on 200 q-values and 80 frames with the Sedlak error model; `trimmed_copy().corrected_copy()`, `get_rg_curve()`, `estimate_mapping()`, `quick_decomposition(num_components=2)` take 6-9 s (`simulate_sample4_like()`: about 1 min), recovered Rg 42.0 / 25.3 (seed 0) in the docstring. Smaller grids (150 q-values) made the automatic trimming fail. Test `test_090_simulate_tiny_387.py` (in the `fast` subset). `get_rg_curve(stride=)` of the proposal not added | ✅ Done |
| [#376](https://github.com/biosaxs-dev/molass-library/issues/376) | Performance | Opt-in `molass.set_cache_dir()` / `MOLASS_CACHE_DIR`: `SecSaxsData.get_rg_curve()` stores and reloads the Rg curve keyed by data and trimming (`RgCurveCache.ssd_cache_path`); corrupt or unwritable cache is not an error | ✅ Done |
| [#377](https://github.com/biosaxs-dev/molass-library/issues/377) | Navigation | `RgCurve.noise()` / `.drop()`, `Decomposition.get_reliable_rg()`, `Decomposition.get_component_extents()`; used by `molass.Continuity` | ✅ Done |
| [#378](https://github.com/biosaxs-dev/molass-library/issues/378) | Observability | `molass.version_info()`: version, source (pyproject or metadata), path, installed-metadata version, `consistent` | ✅ Done |
| [#371](https://github.com/biosaxs-dev/molass-library/issues/371) | Observability | `MappingInfo.quality` (`correlation` of the normalized XR curve and the mapped UV curve, `coverage` of the UV range inside the XR range), `is_plausible()`, quality in `repr`; `SecSaxsData.estimate_mapping` warns below `MIN_SHAPE_CORRELATION` 0.5 / `MIN_COVERAGE` 0.3 (SAMPLE1-6: 0.82-1.0 / 0.99-1.0; shifted by 30 % of the XR range: below 0.3 / 0.7). Thresholds checked Nov 11 on this machine: no warning on EcoCas3 (corr 0.93, coverage 0.96), TfuCas3, proteins5 and the 15 datasets of `tests/generic/130_Mapping` (corr 0.68-1.00; coverage 0.32-1.00, the lowest are 20201005_1 at 0.32 and 20200125_2 at 0.39, close to the 0.3 threshold) | ✅ Done |
| [#372](https://github.com/biosaxs-dev/molass-library/issues/372) | Observability | `quick_decomposition` warns when a component has no Guinier Rg or an Rg outside 0.5x-2x of the reliable data Rg (the cached Rg curve if present, else Guinier fits at 9 frames, about 1 s); names the component and the data range, suggests `proportions=[1]*k` (`QuickImplement.warn_on_implausible_component_rg`) | ✅ Done |
| [#373](https://github.com/biosaxs-dev/molass-library/issues/373) | Testing | `Species(shape=, shape_arg=)` (sphere, ellipsoid, cylinder, chain or a callable `f(q, rg)`; `rg` sets the scale) and `molass.Testing.continuum_species(...)` (documented amplitude convention: summed elution height) | ✅ Done |
| [#379](https://github.com/biosaxs-dev/molass-library/issues/379) | Testing | `FormFactors.sphere_chains_P/Rg` (Pedersen 1997 item 25, folded core with Gaussian tails; closed-form Rg for any number of chains) and `fold_unfold_P/Rg` (fast-exchange two-state mix); `Testing.tail_shape()` / `fold_unfold_shape()` (`Species.shape` callables whose tail share / unfolded fraction is solved for the requested `rg`); `simulate_ssd(xr_sigma=, xr_noise_ratio=, uv_sigma=, trimmed=)` (defaults bit-identical); `molass.Testing.simulate_sample4_like(kind)` = the simulated replacement of the real SAMPLE4 with its geometry, stated error and actual scatter (the first q points scatter 0.02-0.07 of their stated error; using the stated error as noise made the rank-3 denoising of `quick_decomposition` collapse all component Rg to one value). Tests `test_060_fold_unfold_379.py` | ✅ Done (data package and paper pending) |
| [#380](https://github.com/biosaxs-dev/molass-library/issues/380) | Robustness | `SecSaxsData.quick_decomposition(ranks=[...])` is applied through `update_xr_ranks` (it was accepted and silently ignored: `xr_ranks` stayed `None`); a list of the wrong length raises `ValueError`; docstring updated. `rigorous_decomposition` is separately broken (raises `AttributeError: no attribute ssd`) and was not touched. Tests `test_060_quick_ranks_380.py` | ✅ Done |
| [#381](https://github.com/biosaxs-dev/molass-library/issues/381) | Interpretability | Concentration-free volume-of-correlation mass (Rambo and Tainer 2013, integral to q = 0.3 as in ATSAS DATVC, optional `qmax_rg` cut after Grant 2022; no Dmax): `molass.SAXS.VolumeMass.volume_of_correlation` (-> `VolumeMass`: `mass` kDa, `vc`, `qr`, `q_cut`, `reason` when NaN), `Component.get_volume_mass()` (XR components), `SecSaxsData.get_volume_mass_curve()` (-> `VolumeMassCurve`: frames, rg, i0, vc, mass, `plot()`); cookbook section in `docs/after_analysis.rst`. A protein calibration that comes out low: 0.77-0.95 of the sequence mass (median 0.83) on 11 SASBDB protein entries of 13.7-479 kDa, the same as ATSAS DATVC (cut at 8/Rg: 0.62-1.08, wider); within about 10-17 % on SAMPLE1/3/5 components (experiment 57); not for non-protein or non-compact particles; a mass curve follows Rg for equal-mass fold/unfold species. PROTEINS5 (composition not documented, so no mass check): with the peak-positioned decomposition at 561/648/760/825/878 the components come out at 450/153/111/60/35.7 kDa (Rg 69.9/40.3/36.4/31.9/24.3 Å). Tests `tests/generic/220_VolumeMass` | ✅ Done |
| [#390](https://github.com/biosaxs-dev/molass-library/issues/390) | Testing | Photon-counting error model of Sedlak et al. (2017, J. Appl. Cryst. 50, 621-630) for simulated SAXS data, independent of any measured data set: `molass.SAXS.ErrorModel.sedlak_sigma(I, q, scale=100, k=4500, c=0.85, q_arb=0.2, n_buffer=1)` (sigma^2 = [I + 2c I(q_arb)/(1-c)]/(kq) in counts^2, returned in the units of `I`; 1-D profile or SEC matrix, buffer term from the strongest frame), `add_sedlak_noise(I, q, seed)` -> (noisy I, sigma), presets `SYNCHROTRON` / `IN_HOUSE`; `simulate_ssd(xr_error_model="sedlak" or f(I, qv))` uses sigma as noise and stated error (excludes `xr_sigma` / `xr_noise_ratio`). Statistical errors only, validated for q = 0.05-0.35 1/A; does not reproduce the stated-error rise of reduced data at the first and last q points. `Sample4Like` no longer uses the measured-error tables (#391, `simulate_sample4_like(scale=30)`; molass_data still holds the data of 0.6.0 until it is regenerated as 0.6.1). Tests `tests/generic/230_ErrorModel` | ✅ Done |
| [#355](https://github.com/biosaxs-dev/molass-library/issues/355) | Navigation | `Component.skewness()` / `ComponentCurve.skewness()` / `Decomposition.get_skewnesses()` (negative = fronting, any model) and a skewness line in `AnalysisInfo.summary()` | ✅ Done |
| [#356](https://github.com/biosaxs-dev/molass-library/issues/356) | Documentation | One documented public EDM function `molass.SEC.Models.EdmFunction.edm_curve` (keyword arguments; sign convention, b = 0 limit, c0 linearization, dependence on `b*c_inj`, checked numerically; the issue's "a*b*c_inj" is not exact: `a` also sets the retention) | ✅ Done |
| [#357](https://github.com/biosaxs-dev/molass-library/issues/357) | Navigation | `optimize_rigorously(note=...)` stored in `recipe.json` with the analysis folder name at creation; `AnalysisInfo.note` / `moved_from`, shown by `summary()` (a `tag=` is not added) | ✅ Done |
| [#358](https://github.com/biosaxs-dev/molass-library/issues/358) | Robustness | `sys.stdout`/`sys.stderr` are `None` under `pythonw.exe`: progress bars and log handlers tolerate it (`molass.Global.Streams`) | ✅ Done |
| [#382](https://github.com/biosaxs-dev/molass-library/issues/382) | Navigation | One documented call for the XR peaks that the XR/UV mapping confirms (`recommend_decomposition_options()['xr_peakpositions']` against `estimate_mapping().xr_peaks`, tolerance 10 frames: 871 vs 878 on PROTEINS5 needs 7); found while writing molass-gui#14, whose `peak_selection.classify_peaks` is the prototype. Also say in the `quick_decomposition` docstring which of the two to pass as `xr_peakpositions=` | ✅ Done Nov 11: `SecSaxsData.get_confirmed_peaks(tol=10)` (-> `PeakConfirmation`: `positions`, `confirmed`, `confirmed_positions`, `num_mapping_peaks`, `tolerance`; uses the mapping's `xr_peak_frames`, since `xr_peaks` are indices) and `recommend_decomposition_options(confirm_with_uv=False, uv_tolerance=10)`: opt-in, leaves out the unconfirmed peaks only when the mapping rests on >= 3 peaks and >= 2 are confirmed (PROTEINS5 5 of 7; SAMPLE1 and SAMPLE5 have 2 mapping peaks and an unconfirmed real component, so the default stays). Tests `tests/generic/010_DataObjects/test_060_confirmed_peaks.py` |
| [#383](https://github.com/biosaxs-dev/molass-library/issues/383) | Navigation | `XrComponent.get_xy()` (now only `get_icurve().get_xy()`; no did-you-mean hint, cf. #338), `recommend_decomposition_options()['xr_peakpositions']` as a list instead of an ndarray (`x.get(...) or []` raises), and the axes order of `plot_compact()`'s `PlotResult` documented (`axes[1]` is the UV twin of `axes[0]` and receives the mouse events) | ✅ Done Nov 11: `Component.get_xy()` (XR and UV); `xr_peakpositions` a list of ints; `plot_compact()`: `result.axes` is `(xr, uv_spectrum, xr_spectrum)` (the issue's order was of `fig.axes`: the UV twin is not in `axes`), new `result.uv_ax` for the twin that receives the mouse events over the elution panel, all documented. Tests `tests/generic/010_DataObjects/test_070_navigation_383.py` |
| [#385](https://github.com/biosaxs-dev/molass-library/issues/385) | Naming | `DidYouMeanMixin` on `Component` (so `XrComponent` and `UvComponent`): `get_rg`/`rg`/`radius_of_gyration` -> `compute_rg`, `get_peak_top_x`/`peak_position` -> `peak_index`, `get_mass` -> `get_volume_mass`, `get_guinier` -> `get_guinier_object`; the hint table accepts a tuple of candidates (the first that exists wins). The other half of #383. Tests in `test_030_did_you_mean.py` | ? Done Nov 11 |
| [#394](https://github.com/biosaxs-dev/molass-library/issues/394) | Robustness | `score()` of a loaded rigorous result reproduced its stored fv only approximately (-1.4524 vs -1.5403 on a real Q4 analysis): `load_rigorous_result` keeps `_rigorous_params` and `_rigorous_basis`, `score()` builds the optimizer from that basis and evaluates the stored parameters (`use_stored_params=False` opts out; a wrong-length vector raises `ValueError`) | ✅ Done |
| [#395](https://github.com/biosaxs-dev/molass-library/issues/395) | Documentation | `upgrade()` says what it carries over and what it does not; `upgrade(model, match_curves=True)` (GRM, LKM) fits the new components to the source curves (`molass.SEC.Models.MatchCurves`) | ✅ Done |
| [#396](https://github.com/biosaxs-dev/molass-library/issues/396) | Navigation | `molass.fork_analysis(source, new_folder, model, seed, match_curves, ...)`: a new analysis from the best result under another model or the same one, seeded and recorded in `recipe.json` (`forked_from`, `seeded_from`, `seed_params`); `JobInfo.first_fv`, `start_fv`; `fork_source()` / `info=` for callers that already hold the decomposition; `ForkPlan.score()` | ✅ Done |
| [#397](https://github.com/biosaxs-dev/molass-library/issues/397) | Observability | Progress of a running subprocess in `RUN_MANIFEST.json` (`ManifestWatcher`, `seconds_per_callback`, phase `optimizing`); atomic manifest writes | ✅ Done |
| [#398](https://github.com/biosaxs-dev/molass-library/issues/398) | Output | `quiet_legacy(debug)`: the printed output of legacy code is discarded by default (`set_molass_options(quiet=True)` is the default), other warnings are kept, the discarded tail is attached to a failing call | ✅ Done |
| [#399](https://github.com/biosaxs-dev/molass-library/issues/399) | Infrastructure | `molass.Global.ArrayBundle`: named arrays for a child process (pickle, disk and shared-memory transports), `XrData` / `RgCurve` `to_bundle` / `from_bundle` | ✅ Done |
| [#400](https://github.com/biosaxs-dev/molass-library/issues/400) | Infrastructure | `SecSaxsData.start_rg_curve_process`: the Rg curve in a child process (no GIL competition with a GUI thread; molass-gui#23) | ✅ Done |
| [#401](https://github.com/biosaxs-dev/molass-library/issues/401) | Observability | `progress_cb(stage, fraction)` for `rebuild_decomposition_from_recipe`, `load_analysis`, `load_analysis_session`, `plan_fork` and `fork_analysis`; their docstrings point to `analysis_status()` / `light=True` (a separate `inspect_analysis` is not needed: `analysis_status` is it) | ✅ Done |
| [#402](https://github.com/biosaxs-dev/molass-library/issues/402) | Testability | `reload()` of molass modules in `optimize_rigorously`, `make_rigorous_decomposition_impl`, `Score` and the current-state loader only with `debug=True` (it undid monkeypatches) | ✅ Done |
| [#403](https://github.com/biosaxs-dev/molass-library/issues/403) | Documentation | Thread safety: `score()` already had the warning; `load_rigorous_result` points to it, and `get_rg_curve()` says it is safe on a worker thread or in a child process | ✅ Done |
| [#404](https://github.com/biosaxs-dev/molass-library/issues/404) | Output | The rigorous setup blocks use `quiet_legacy` instead of `warnings.simplefilter("ignore")`: warnings meant for the user are no longer swallowed | ✅ Done |

### Newly filed (November 30, 2026)

AI-friendliness assessment of a session on fronting against interparticle effects over the 250 local data sets (molass-researcher experiment 68) and of a GUI session export that failed with "SVD did not converge". Issues #405-#423 (November 2026) are not listed in the tables above yet. #424-#426 were implemented the same day; #428, #429, #432 and #433 (and molass-legacy #105, and the `access_test` race behind #410) later the same evening; #427, #430 and #431 on December 1.

| GitHub Issue | Class | Description | Status |
|-------------|-------|-------------|--------|
| [#424](https://github.com/biosaxs-dev/molass-library/issues/424) | Interpretability | One plain verdict in `second_direction_report()` (`none` / `baseline` / `c2` / `unclear` / `not_c2`; `report.verdict`, `headline`, `meaning`; `second_direction_verdict()`), calibrated on simulated truths: a c^2 truth is never read `not_c2`, species and drift never `c2` | ✅ Done |
| [#425](https://github.com/biosaxs-dev/molass-library/issues/425) | Correctness | The hysteresis of the report was over-normalised by 1.29 (the displayed reference range 0.95-1.04 did not contain the library's own value 0.72-0.85 on interparticle truths): found by comparing the displayed range with the value on its reference truth | ✅ Done |
| [#426](https://github.com/biosaxs-dev/molass-library/issues/426) | Robustness | `upgrade('edm')` collapsed to a zero curve from an absurd free-EDM start and the rank-2 step then failed as "SVD did not converge": restarts from other shared `t0` starts when the result is collapsed, a warning when even the best is, and a clear `ValueError` naming the component in both rank-2 methods | ✅ Done |
| [#427](https://github.com/biosaxs-dev/molass-library/issues/427) | Observability | `Decomposition.fit_quality()` (relative residual against the source EGH fit, per-component height ratio, finite check, verdict) and a warning when an upgrade fits much worse than EGH | ✅ Done (`fit_quality()`, the `upgrade()` warning for `'poor'`/`'failed'`, the verdict in the `'auto'` title of `plot_components()`) |
| [#428](https://github.com/biosaxs-dev/molass-library/issues/428) | Naming | `plot_compact()` raises `AttributeError` for data without UV because `get_mapping()` returns the bare tuple `(1, 0)` (11 of 257 local folders; the GUI Naive View cannot open them) | ✅ Done (an XR-only path in `plot_compact`; `get_mapping()` still returns `(1, 0)`, which the Rigorous code unpacks) |
| [#429](https://github.com/biosaxs-dev/molass-library/issues/429) | Workflow friction | The EDM path still prints `guess_init_params` / `area ratio=` to stdout despite `quiet` (`EdmEstimatorImpl.py`, legacy `EDM.py`, `RobustEDM.py`): route through logging | ✅ Done (the estimator prints are `logger.debug`; `upgrade()` itself was already quiet since #398; needs the matching molass-legacy change) |
| [#430](https://github.com/biosaxs-dev/molass-library/issues/430) | Navigation | A data-set inventory (`DataUtils.inventory`: folder, frames, has-UV, exclusion reason) and a working `walk_folders` (the filter is a no-op and not passed on in the recursion) | ✅ Done (`inventory()` reproduces the hand-written 68a inventory: 257 kept; `walk_folders` filter fixed) |
| [#431](https://github.com/biosaxs-dev/molass-library/issues/431) | Interpretability | `Curve.peak_shape()`: model-free half-height asymmetry and skewness of the main peak (the `tau` of a recommended decomposition is about 0 when extra components carry the asymmetry) | ✅ Done (`curve.peak_shape()`, `ssd.xr.peak_shape()` / `ssd.uv.peak_shape()`; window = valleys to neighbouring major peaks) |
| [#432](https://github.com/biosaxs-dev/molass-library/issues/432) | Naming | `ComponentCurve.param_dict()` / named access: `get_params()[3]` is `tau` for EGH but `b` for EDM | ✅ Done (`param_dict()`, `param_names()`, `tau`, `b`; `AttributeError` where the model has none) |
| [#433](https://github.com/biosaxs-dev/molass-library/issues/433) | Interpretability | A `reasons` list in `recommend_decomposition_options()`: the `proportions` key is trivial for one component (27 of 122) and a real equal split for others (23 of 131) | ✅ Done (`reasons` is an attribute of a `RecommendedOptions` dict subclass, not a key, so `quick_decomposition(**opts)` is unchanged) |
| [#434](https://github.com/biosaxs-dev/molass-library/issues/434) | Interpretability | Per-component Guinier extensibility (lower-q bend of the Guinier plot against the line from q Rg 0.7-1.2, at rank 1 and rank 2; plus the c-regression and the condition number of the elution rows) and a per-component ranks hint built on it (`bend` and `improved`): `recommend_decomposition_options()` gives `[2] * n`; the rule gives SAMPLE3 [2], `OAGI_INTERPARTICLE` [2, 2], SAMPLE1 [1, 1] (v3, Dec 1; thresholds provisional, OAGI used for tuning) | Open (filed Dec 1, 2026) |
| [#435](https://github.com/biosaxs-dev/molass-library/issues/435) | Interpretability | `rank2_report` / `get_xr_matrices` do not say whether the correction straightens or adds a bend of the lower-q Guinier plot (SAMPLE1: it adds one), whether the low-q change follows c, or that components are degenerate; uses the test of #434 (v3, Dec 1) | Open (filed Dec 1, 2026) |
| [#436](https://github.com/biosaxs-dev/molass-library/issues/436) | Interpretability | Flag a peak that is truncated by the end of the data (the elution ends inside the peak: `20180526/OA` ends at 65 % of the apex; the baseline cannot be anchored, the tail carries a high-q drift) | Open (filed Dec 1, 2026) |
| [#437](https://github.com/biosaxs-dev/molass-library/issues/437) | Naming | `second_direction_report(q_max=, q_min=)` as parameters instead of the module constant `Q_HI` (the verdict of ovalbumin alone is `c2` / `unclear` / `not_c2` for q_max 0.10 / 0.15 / 0.25) | Open (filed Dec 1, 2026) |
| [#438](https://github.com/biosaxs-dev/molass-library/issues/438) | Navigation | `Decomposition.get_component_windows(level)`: the frame window (column indices) of each component for the per-peak reports; written by hand in about twelve scripts | Open (filed Dec 1, 2026) |
| [#439](https://github.com/biosaxs-dev/molass-library/issues/439) | Interpretability | `Decomposition.plot_guinier_extensibility()`: the reference line extended to the lowest q and the lower-q departure at rank 1 and rank 2 (GUI follow-up: molass-gui#32) | Open (filed Dec 1, 2026) |
| [#440](https://github.com/biosaxs-dev/molass-library/issues/440) | Interpretability | Corrected-profile propagated uncertainties can explode when the denoised-matrix pseudoinverse retains near-zero numerical directions; nonlinear corrected-profile uncertainties also need validation | ✅ Done on main (2ae3995 the cut-off; this commit: what Pe is, the validation test, `uncertainty` in `rank2_report`; unreleased). Not done: propagation through the actual operator and an opt-in bootstrap (follow-up issue) |
| [#441](https://github.com/biosaxs-dev/molass-library/issues/441) | Safety | Rank-1 / rank-2 profiles of a component without changing the decomposition (`get_xr_matrices(ranks=...)` or a context manager); `recommend_ranks` (#434) restores `xr_ranks` by hand | Open (filed Dec 2, 2026) |
| [#442](https://github.com/biosaxs-dev/molass-library/issues/442) | Interpretability | State the scale of the component curves and which curve (EGH or refined) the rank-2 correction uses; `get_component_curves(normalized, refined)` | Open (filed Dec 2, 2026) |
| [#443](https://github.com/biosaxs-dev/molass-library/issues/443) | Testability | `molass.Testing.interparticle_cases`: multi-component frames with the baseline / drift / aggregate / overlap controls | Open (filed Dec 2, 2026) |
| [#444](https://github.com/biosaxs-dev/molass-library/issues/444) | Naming | `get_xr_matrices()` returns a plain 4-tuple `(M, C, P, Pe)` with `C` before `P`: return a namedtuple (still unpackable); an unpack of three values failed in the S1 session | ✅ Done on main (abf8442; `XrMatrices` / `UvMatrices`; unreleased) |
| [#445](https://github.com/biosaxs-dev/molass-library/issues/445) | Navigation | The `get_xr_matrices()` docstring names `xr.qv` but not the frame numbers (`xr.jv`) | ✅ Done on main (abf8442; unreleased) |
| [#446](https://github.com/biosaxs-dev/molass-library/issues/446) | Observability | `load_analysis()` of a finished GRM analysis takes about 90 s and prints one line; state the duration and stages, mention `light=True` / `analysis_status()` and the poor-fit warning | ✅ Done on main (3d773a3; notices on by default, `set_progress(False)` silences; unreleased) |
| [#447](https://github.com/biosaxs-dev/molass-library/issues/447) | Interpretability | `Decomposition.get_r_matrix()`: R, its polar factors S and Q, singular values, \|det R\|, angles and the non-negativity window as one call, with the conventions (which matrix, where the singular values go, signs, normalization) explicit; the numbers of Supplementary Text S1 now come from a researcher script (low priority; not a friction met in the session) | ✅ Done on main (unreleased; `get_r_matrix` reproduces R, the singular values 1.717 / 0.225 / 0.005 and the window -9.5 to 9.8 degrees of `frozen_q1_rmatrix_grm.json`) |
| [#449](https://github.com/biosaxs-dev/molass-library/issues/449) | Testability | `InterparticleCase.to_ssd()`: the multi-component cases and the baseline / drift / aggregate / overlap controls can be run through `trimmed_copy().corrected_copy().quick_decomposition(n)` | ✅ Done on main (unreleased; all five cases tried, the first profile within 0.03 of the truth at low q; the UV matrix is built from the true curves, the controls are in the XR frames only) |
| [#450](https://github.com/biosaxs-dev/molass-library/issues/450) | Interpretability | Is the soft-bounded `K` quantised? | ✅ Answered and documented (`SoftBoundedInfo`): not quantised (scatter 0.002 over 12 seeds), same window every run; it is the lowest-q window mean of `\|B/A\|` (0.198 for K = 0.255 there, 0.197 with the true curve), 0.167 with the library curve, 0.09 at noise x4 where the refinement ends at a bound. Not done: no change of the estimator; the dependence of `K` on the curve at higher noise is not part of `Pe` |
| [#200](https://github.com/biosaxs-dev/molass-library/issues/200) | Navigation | `Decomposition.get_pr()`: P(r) of the components (`PrCurve`) from the DENSS transform of `estimate_dmax` | ✅ Done on main (unreleased). Not done: the Dmax estimate takes about 40 s per profile and can be too large for sharp-edged shapes (`dmax=` skips it); no plot method |
| [#205](https://github.com/biosaxs-dev/molass-library/issues/205) | Observability | A subprocess that dies before its first callback is silent: `live_status()['error']`, manifest `error`, phase `'failed'` | ✅ Done on main, short-term part (unreleased). Not done: the concurrent data export of the parent (long-term part) is unchanged |
| [#256](https://github.com/biosaxs-dev/molass-library/issues/256) | Observability | Progress bars in notebook output look frozen: text bars in a Jupyter kernel (the saved widget is a frozen first frame) | ✅ Done on main (unreleased; `MOLASS_PROGRESS_STYLE=widget` restores the widgets) |
| [#405](https://github.com/biosaxs-dev/molass-library/issues/405) | Navigation | `molass.fork_analysis(src, new, decomp_params=...)`: a sibling analysis with other quick-decomposition hints, no finished job needed, `forked_changes` in `recipe.json` | ✅ Done on main (unreleased). Not done: not combined with a model change; the start score is `plan.score()` (not computed automatically in a dry run) |
| [#406](https://github.com/biosaxs-dev/molass-library/issues/406) | Safety | Recipe pipeline from a recipe dict / `AnalysisInfo.quick_decomposition(**hints)`; warning for `quick_decomposition` on uncorrected trimmed data; the component-count error | ✅ Done on main (unreleased). Not done: the warning is for trimmed data only (raw data is not warned about) |
| [#407](https://github.com/biosaxs-dev/molass-library/issues/407) | Interpretability | SV saturates; `Score.explain()`, `sv_saturated`, `valid` / `reason` | ✅ Done on main (unreleased). Not done: `valid=False` was tested on the unpacking of the result, not on a real out-of-bounds start |
| [#408](https://github.com/biosaxs-dev/molass-library/issues/408) | Reproducibility | `optimize_rigorously(seed=)`, `fork_analysis(seed_value=)`; determinism documented | ✅ Done on main (unreleased). Not done: every round of `num_jobs` uses the same seed; cross-machine differences (#386) are only documented |
| [#409](https://github.com/biosaxs-dev/molass-library/issues/409) | Safety | `molass.stop_analysis()`: a stop file honored between jobs, `force=True` terminates the subprocess | ✅ Done on main (unreleased). Not done: a single job and the monitor's auto-resume do not look at the file (they are legacy code); use `force=True` |
| [#410](https://github.com/biosaxs-dev/molass-library/issues/410) | Safety | The optimizer subprocess gets its own settings folder and `threads=` | ✅ Done on main (unreleased). Not done: the calling process keeps the settings folder named after its script; a Resume from the monitor uses the environment of that moment |
| [#494](https://github.com/biosaxs-dev/molass-library/issues/494) | Observability | Rigorous and quick decompositions report implausible component Rg, boundary-apex, and area-share findings through `AnalysisInfo.diagnose()`, `decomp.diagnostics()`, and `print(info)` summaries | ✅ Done on main (unreleased) |
| [#476](https://github.com/biosaxs-dev/molass-library/issues/476) | Interpretability | `rank2_report()`: `c_dependence` (finding `c_dependence_loop`), `rg_against_c`; `get_xr_matrices()` warns about `rank2_adds_bend`, `lowq_upturn`, `components_degenerate` (`molass.LowRank.CDependence`) | ✅ Done on main (unreleased). Not done: `c_dependence_loop` is not in the `UserWarning` (on 20180526/OAGI it depends on the trimming); thresholds not checked on more data |
| [#478](https://github.com/biosaxs-dev/molass-library/issues/478) | Interpretability | `rigorous_bound_report()`: parameter names for SDM / LKM / GRM, `min_violation=` filter; molass-gui shows actionable bound entries and a clipped start | Items 1 and 3 ✅ Done on main (unreleased; molass-gui 1647e63). Open: thresholds of the quick `bound_report()` (item 2) |
| [#489](https://github.com/biosaxs-dev/molass-library/issues/489) | Testability | Known truth on real geometry: `simulate_ssd(like=, interaction=, xr_error_model="like")`, `Interaction` (hard sphere / Percus-Yevick, total / own concentration), `Species.from_curve` (EDM or any curve), `truth_curves`, `decomp.with_ccurves`, `TabulatedCurve`, `ErrorModel.calibrate_scale` | ✅ Done on main (unreleased) |
| [#448](https://github.com/biosaxs-dev/molass-library/issues/448) | Correctness | `Pe` of soft-bounded profiles is propagated through the estimator, including the noise of the fitted c^2 ratio: scatter over noise / `Pe` 1.0-1.35 at all q (was 0.25-4.2) | ✅ Done on main (unreleased). Not done: the opt-in bootstrap |
| [#386](https://github.com/biosaxs-dev/molass-library/issues/386) | Reproducibility | Cause named: the CPU kernel of OpenBLAS; `version_info()` shows it, the pytest header prints it, cookbook note on what is stable | ✅ Done on main (unreleased) |
| [#455](https://github.com/biosaxs-dev/molass-library/issues/455) | Observability | `trimmed_copy()` hides the fitted XR-UV mapping (slope 0.54 instead of about 1 on the 2000-frame cytochrome C run): expose it and warn when the slope is far from 1 | Open |
| [#456](https://github.com/biosaxs-dev/molass-library/issues/456) | Interpretability | `explain_component_count()` for the EGH peeling count (peaks, spacing ratios, merge threshold, merges; see #454) | Open |
| [#457](https://github.com/biosaxs-dev/molass-library/issues/457) | Interpretability | `describe_objective()`: terms, weights, flags (the default Guinier term is the Rg-curve deviation) | Open |
| [#458](https://github.com/biosaxs-dev/molass-library/issues/458) | Safety | Warn when `remove_unwanted_elements` drops elements; `Curve.max_y` is lazy | ✅ Done on main (unreleased; `Curve.max_i/max_x/max_y` are properties computed on first access; `UserWarning` from `adapted_decomp_result` naming the dropped components and their area proportions). Not done: the legacy `remove_unwanted_elements` itself still only logs |
| [#459](https://github.com/biosaxs-dev/molass-library/issues/459) | Usability | The Rg axis of the elution plot (Quick View) was set by the noisy off-peak points (0-157 for a component of Rg 11.4) | ✅ Done on main (unreleased; the upper limit is 2 x the larger of the model Rg and the 95th percentile of the Rg points with a score of at least 0.5; `rg_ylim=` overrides). Not done: the 0.5 score and the 95th percentile are not tuned on more than six data sets |
Comments with new evidence on existing issues: #410 (the `access_test` race in molass-legacy `PersistentPy.py` / `PersistentInfo.py`: 8 of 250 parallel runs failed with a bare `AssertionError`), #366 (the shared EDM `t0` ranges from -1625 to 824 over 38 sets; no single start is best), molass-gui#19 (an error report and the versions in the export). Filed in molass-legacy: [#105](https://github.com/biosaxs-dev/molass-legacy/issues/105) (`edm_func` overflow warning in the `b = 0` branch for `t < 0`; fixed and closed). The #410 race itself is fixed in molass-legacy (unique probe file); #410 stays open for the per-run default settings folder. Recorded, not filed (cause not investigated): a run of `tests/specific/200_Rigorous -m "not slow"` did not finish in 30 minutes (see `tests/generic/README.md`).

**#290 details**: root cause was discoverability, not missing functionality --
`RunInfo.restore()` + `load_best()` already correctly solve "get a plottable
Decomposition for the best completed result," but `restore()` was not exported
from `molass.Rigorous`, and `reconnect()`'s own docstring never mentioned it
exists (and its worked example would itself raise `ValueError` in practice,
since bare `reconnect()` leaves `self.decomposition = None`). Fixed: exported
`restore`; rewrote `reconnect()`'s docstring (removed a duplicate `load_best`
entry, added a correct example using `restore()`, documented the `score()`
optimizer-reattachment requirement); clearer `load_best()` error message
pointing to `restore()`; added a docstring to `get_current_decomposition()`
(previously had none) and made `construct_decomposition_from_results()` prefer
`run_info.analysis_folder` over the legacy global setting when available
(molass-library commit [b61738a](https://github.com/biosaxs-dev/molass-library/commit/b61738a)).
The true root cause of the *original* bad notebook, however, was in
`molass-gui`: `build_restore_notebook()`'s idle/completed branch manually
reattached an optimizer to a bare `reconnect()` handle to plot a `Score`
object, never producing an updated `Decomposition` -- fixed there too, using
`restore()` + `load_best()` directly
([molass-gui@7a24e68](https://github.com/biosaxs-dev/molass-gui/commit/7a24e68)).

**Workaround in the meantime**: `molass.Rigorous.CurrentStateUtils.load_rigorous_result(decomp,
analysis_folder, rgcurve=...)` — a free function, not yet a documented `RunInfo` method — builds
a correct, optimized `Decomposition` from disk and is what actually worked.
