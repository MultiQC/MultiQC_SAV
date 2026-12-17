# MultiQC_SAV Changelog

## [0.3.0](https://github.com/MultiQC/MultiQC_SAV/releases/tag/v0.3.0) - 2026-12-17

### Added

- Interactive flowcell per-tile P90 intensity heatmap across all lanes, surfaces, and swaths ([#17](https://github.com/MultiQC/MultiQC_SAV/pull/17))
- Automated unit and MultiQC `--strict` integration test suite (`tests/`) executed in CI ([#17](https://github.com/MultiQC/MultiQC_SAV/pull/17), [#18](https://github.com/MultiQC/MultiQC_SAV/pull/18))
- Multi-arch Docker image (`ghcr.io/multiqc/multiqc_sav`) extending `ghcr.io/multiqc/multiqc` and Renovate dependency automation ([#18](https://github.com/MultiQC/MultiQC_SAV/pull/18))

### Changed

- Aligned Python support with MultiQC (`>=3.10, !=3.14.1`), raised `multiqc>=1.32` floor, migrated to PEP 639 `license = "MIT"`, and SHA-pinned GitHub Actions ([#16](https://github.com/MultiQC/MultiQC_SAV/pull/16), [#18](https://github.com/MultiQC/MultiQC_SAV/pull/18))
- Replaced slow per-row `.iterrows()` imaging parsing and redundant `interop.summary()` calls with `plot_by_cycle`, direct tile-metric joins, selective InterOp loading, and single-pass summarization (~6.5× faster on NovaSeq 6000) ([#18](https://github.com/MultiQC/MultiQC_SAV/pull/18))
- Rendered `% PF vs % Occupied` as a lossless 1-trace-per-lane interactive Plotly scatter to eliminate Kaleido flat-plot fallbacks on high-density flowcells ([#18](https://github.com/MultiQC/MultiQC_SAV/pull/18))
- Updated `.gitignore` to ignore generated MultiQC plot directories ([#15](https://github.com/MultiQC/MultiQC_SAV/pull/15))

### Fixed

- Fixed lane color indexing bug in the imaging scatter plot for high lane counts ([#12](https://github.com/MultiQC/MultiQC_SAV/pull/12))
- Replaced third-party `importlib_metadata` with stdlib `importlib.metadata` and derived `__version__` from package metadata ([#16](https://github.com/MultiQC/MultiQC_SAV/pull/16), [#18](https://github.com/MultiQC/MultiQC_SAV/pull/18))
- Moved built-in `interop` exclusion to a `config_loaded` hook so `-m interop` and `-e SAV` work without mutating `avail_modules`, and made `sav_execution_start` idempotent ([#18](https://github.com/MultiQC/MultiQC_SAV/pull/18))
- Derived run names from the run directory instead of its parent, scoped multi-run anchors/IDs/titles uniquely, and removed internal `_run_dir` from `multiqc_sav.txt` exports ([#18](https://github.com/MultiQC/MultiQC_SAV/pull/18))
- Transposed Q-score heatmap axes (cycles on X, Q-scores on Y, 1-based, non-sample axes) and fixed Q-score histogram Y-axis units (`million` vs `billion`) and RTA4 bin overlap ([#18](https://github.com/MultiQC/MultiQC_SAV/pull/18))
- Restored Intensity per Cycle plots on blue/green sequencers (`MiSeq i100`, `NextSeq 2000`, `NovaSeq X`) using per-cycle median intensity instead of tile sums ([#18](https://github.com/MultiQC/MultiQC_SAV/pull/18))
- Fixed 2×–4× lane cluster/read overcounting in `Clusters/Reads per Lane`, missing `% Pf` in General Statistics, and `Density`/`Density Pf` units (`K/mm2`) ([#18](https://github.com/MultiQC/MultiQC_SAV/pull/18))

## [0.2.0](https://github.com/MultiQC/MultiQC_SAV/releases/tag/v0.2.0) - 2025-12-18

This release includes a major refactor to follow MultiQC best practices and modernize the codebase.

### Major Changes

- Converted to hook-based plugin architecture ([#7](https://github.com/MultiQC/MultiQC_SAV/pull/7))
- Refactored SAV module to follow MultiQC best practices ([#11](https://github.com/MultiQC/MultiQC_SAV/pull/11))

### Added

- Comprehensive type hints throughout the codebase
- VS Code devcontainer configuration for easier development
- CI/CD tooling with GitHub Actions workflows
- Developer documentation (CLAUDE.md)
- mypy configuration for static type checking
- New test data for additional sequencer platforms (NextSeq 2000, NovaSeq X)

### Changed

- Migrated from `setup.py` to modern `pyproject.toml` packaging
- Applied ruff UP and SIM rules for cleaner code
- Removed Python 3.13 upper bound constraint
- Updated MultiQC logo

### Fixed

- Search patterns configuration
- Sample name ignore list now correctly prevents report generation when all samples are filtered

## [0.0.3](https://github.com/MultiQC/MultiQC_SAV/releases/tag/v0.0.3) - 2022-02-22

Fix parsing of date notation in NSQ2K `RunInfo.xml`

## [0.0.2](https://github.com/MultiQC/MultiQC_SAV/releases/tag/v0.0.2) - 2021-06-09

This release improves the filename matching and updates the search patterns for the SAV module.

## [0.0.1](https://github.com/MultiQC/MultiQC_SAV/releases/tag/v0.0.1) - 2021-05-19

Initial release of the MultiQC SAV plugin.

### Added

- InterOp-based visualizations for Illumina sequencing metrics
- Read and lane summary tables
- Q-score heatmap and histogram
- Clusters per lane plot
- Occupancy vs PF (pass filter) plot
- By-cycle metrics visualization
- Support for MiSeq, HiSeq, NextSeq, and NovaSeq platforms
- Test data for multiple sequencer types
- GitHub Actions CI workflow
