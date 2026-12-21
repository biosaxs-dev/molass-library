# Release procedure (molass-legacy, molass-library, molass-gui)

Written 2026-12-16 after the release of molass_legacy 1.7.5, molass 1.4.2 and molass-gui 0.8.1 (molass-library#479, #480). A PyPI upload cannot be undone: ask the author for a final go-ahead before step 4.

## Order

1. **molass-legacy** first, then **molass-library** (it requires `molass_legacy>=<new>` in `pyproject.toml`), then **molass-gui** (it requires both). A library CI run on a commit that pins an unpublished legacy version cannot resolve it.
2. Only the repositories that changed are released; the order of the others stays.

## Per repository

1. **Release commit**, message `Release X: changelog, version`:
   - `CHANGELOG.md` (library `molass/CHANGELOG.md`, legacy `molass_legacy/CHANGELOG.md`, gui `molass_gui/CHANGELOG.md`): the "Unreleased" section becomes `## X (YYYY-MM-DD)` with a headline and **Changed (behavior)**, **Added**, **Fixed**, **Requires**. Numbers quoted there must be the final ones (molass-researcher#26).
   - `pyproject.toml`: `version`, and the `Requires` pins (`molass>=`, `molass_legacy>=`).
   - library only: `molass/CONTEXT.md` (`requires("X")`); gui: `molass_gui/CONTEXT.md` if the Quick View or menus changed.
   - library only: `python -m molass.api.build` (the task index `molass/api_index.json` and `molass/API_INDEX.md` must match the docstrings of the release; `tests/generic/005_api` checks it).
2. **Tests before the release** (see below).
3. `git push`.
4. `gh workflow run upload_to_pypi.yml --repo biosaxs-dev/<repo>` (manual workflow: builds, publishes to PyPI, tags `v<X>` from `pyproject.toml`); `gh run watch <id> --exit-status`.
5. **GitHub Release by hand**: title `molass X` (legacy `molass_legacy X`, gui `molass-gui X`), body = the CHANGELOG section of that version (`gh release create vX --repo biosaxs-dev/<repo> --title "..." --notes-file <file> --latest`). The gui repo then builds the portable zip (`build_portable_zip.yml`) by itself.
6. **Check**: the PyPI version (`https://pypi.org/pypi/<package>/json`), the tag (`git ls-remote --tags`), and, after all three, `py -3.14 -m pip install --dry-run --no-deps molass==X molass-legacy==Y molass-gui==Z` and `molass.requires("X")`.

## Tests before a release (molass-library#480)

- Fast set (minutes): `py -3.14 -m pytest tests/generic -m fast`.
- **Release set (about 50 minutes on the author's machine, 2026-12-16: 779 passed, 2 failed):** `py -3.14 -m pytest tests/generic tests/specific/300_SEC_Models -q` plus the specific tests of the changed modules. It found the one real bug of that release (`check_upgrade` raised on a stub result, `tests/generic/test_quiet_legacy_398.py`); run it in the background and do not publish before it has finished.
- Known failure, unrelated: `tests/specific/300_SEC_Models/test_060_component_skewness_355.py::test_analysis_summary_survives_a_result_that_cannot_give_skewness`.
- molass-gui: `py -3.14 -m pytest` in the repository (247 passed on 2026-12-16).
- molass-legacy has no test suite that guards a release.
