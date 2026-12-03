<h1 align="center"><a href="https://biosaxs-dev.github.io/molass-library"><img src="docs/_static/molass-title.png" width="300"></a></h1>

<p align="center">
<a href="https://doi.org/10.21105/joss.10403"><img src="https://joss.theoj.org/papers/10.21105/joss.10403/status.svg" alt="DOI"></a>
</p>

Molass Library is a rewrite of [MOLASS](https://pfwww.kek.jp/saxs/MOLASSE.html), a tool for the analysis of SEC-SAXS experiment data currently hosted at the Japanese synchrotron radiation facilities, [Photon Factory](https://pfwww.kek.jp/saxs/MOLASSE.html) and [SPring-8](https://www.riken.jp/en/research/labs/rsc/rd_ts_sra/life_sci_res_infrastruct/index.html)

## Tested Platforms

Continuous integration tests run on:
- Python 3.12, 3.13, 3.14 on Ubuntu (latest)
- Python 3.12, 3.13, 3.14 on Windows (latest)

## Installation

**Requirements:** Python 3.12, 3.13, or 3.14

**Linux (Ubuntu/Debian) prerequisites:**

Before installing on Linux, ensure system build tools are available (needed to compile C extensions such as `ultranest`):

```
sudo apt install build-essential python3-dev
```

To install this package, use pip as follows:

```
pip install -U molass
pip install molass_data  # Sample datasets for tutorials and testing
```

If your data lives in Dropbox, `pip install molass[dropbox]` adds an
API-based local cache (`molass.DataUtils.sync_dropbox_folder`) that avoids
the repeated re-downloads that can happen when reading directly from a
Dropbox-desktop-synced folder. See `molass/DataUtils/DropboxSync.py` for setup.

For development (requires `molass-legacy` as a sibling directory):

```
git clone https://github.com/biosaxs-dev/molass-library
git clone https://github.com/biosaxs-dev/molass-legacy
cd molass-library
pip install -e ".[testing]"
pip install molass_data
```

## Quick Start

For a hands-on introduction, see the tutorial's [Quick Start](https://biosaxs-dev.github.io/molass-tutorial/quick-start) section, or run the corresponding test file:

```python
pytest tests/tutorial/01-quick_start.py -v
```

> **Note:** Running tests requires the development install. See [CONTRIBUTING.md](CONTRIBUTING.md) for setup instructions.

The [molass-beginner](https://github.com/biosaxs-dev/molass-beginner) repository provides an interactive onboarding experience in VS Code Agent mode.

### Component rank recommendation (experimental)

After choosing the number of components, `Decomposition.recommend_ranks()` provides a per-component hint about whether rank 2 is supported:

```python
recommendation = decomp.recommend_ranks()
print(recommendation)
decomp.update_xr_ranks(recommendation.ranks)
```

Only components labelled **recommended** are assigned rank 2 in `recommendation.ranks`; **possible** means the Guinier-region check fires but the matched-filter check does not, so review for overlap or other artefacts. Use `recommendation.ranks_with_possible` to assign rank 2 to **possible** components as well (in the simulated benchmark 94 % of "possible" runs were truly interacting, 1.7 % of no-interaction controls were flagged, mostly by overlap). The recommendation requires the stated errors (`decomp.xr.E`) and is experimental; it assumes a spherical form factor and its thresholds have limited validation. The default also runs the slower Guinier-region check; use `with_r1=False` to skip it.

## Documentation

- **Beginner Onboarding:** https://github.com/biosaxs-dev/molass-beginner — Agent-mode first-run guide, for first-time users
- **GUI:** https://github.com/biosaxs-dev/molass-gui — Tkinter desktop app, for users who prefer a guided point-and-click workflow over notebooks
- **Tutorial:** https://biosaxs-dev.github.io/molass-tutorial — practical usage, for beginners
- **Essence:** https://biosaxs-dev.github.io/molass-essence — theory, for researchers
- **Technical Report:** https://biosaxs-dev.github.io/molass-technical — technical details, for advanced users
- **Reference:** https://biosaxs-dev.github.io/molass-library — function reference, for coding
- **Legacy Repository:** https://github.com/biosaxs-dev/molass-legacy — legacy code

## Citation

If you use Molass Library in your research, please cite the JOSS paper:

> Takahashi, M., & Shimizu, N. (2026). Molass Library: A Python Package for SEC-SAXS Data Analysis. *Journal of Open Source Software*, 11(124), 10403. https://doi.org/10.21105/joss.10403

```bibtex
@article{Takahashi2026,
  doi = {10.21105/joss.10403},
  url = {https://doi.org/10.21105/joss.10403},
  year = {2026},
  publisher = {The Open Journal},
  volume = {11},
  number = {124},
  pages = {10403},
  author = {Masatsuyo Takahashi and Nobutaka Shimizu},
  title = {Molass Library: A Python Package for SEC-SAXS Data Analysis},
  journal = {Journal of Open Source Software}
}
```

See also [`CITATION.cff`](CITATION.cff) for citing the software itself.

## Community

To join the community, see:

- **Handbook:** https://biosaxs-dev.github.io/molass-develop — maintenance, for developers
- **Contributing:** [CONTRIBUTING.md](CONTRIBUTING.md) — how to contribute
- **Support:** [GitHub Issues](https://github.com/biosaxs-dev/molass-library/issues) — questions, bugs, and feature requests

Especially for testing, see the first two sections in
- **Testing:** https://biosaxs-dev.github.io/molass-develop/chapters/06/testing.html

## Copilot Usage

Context is auto-loaded from `.github/copilot-instructions.md` when using GitHub Copilot in Agent mode ([AI Context Standard](https://github.com/freesemt/ai-context-standard)).

For behavioral rules and user-type guidance, see [`Copilot/copilot-guidelines.md`](https://github.com/biosaxs-dev/molass-library/blob/main/Copilot/copilot-guidelines.md).

## Optional Features

**Excel reporting (Windows only):**

If you want to use Excel reporting features (Windows only) for backward compatibility, install with the `excel` extra:

```
pip install -U molass[excel]
```

> **Note:** The `excel` extra installs `pywin32`, which is required for Excel reporting and only works on Windows.

