# AGENTS.md

This file provides guidance for AI coding agents when working with the MultiQC_SAV plugin.

## Project Overview

MultiQC_SAV is a plugin for [MultiQC](https://multiqc.info/) that parses InterOp files from Illumina sequencers and generates tables and graphs for quality control metrics. It leverages the [Illumina InterOp Python API](https://github.com/Illumina/interop) to read binary metric files.

## Project Structure

```
MultiQC_SAV/
├── multiqc_sav/                    # Main plugin package
│   ├── __init__.py                 # Package version (derived from importlib.metadata)
│   ├── multiqc_sav.py              # Plugin hook (before_config)
│   └── modules/
│       ├── __init__.py
│       └── sav/
│           ├── __init__.py
│           ├── sav.py              # Main SAV module, summaries, Q-score & imaging plots
│           ├── headers.py          # MultiQC summary table column definitions
│           └── flowcell.py         # Flowcell per-tile P90 intensity heatmap widget
├── tests/                          # Automated unit & MultiQC integration tests
│   ├── test_flowcell.py
│   ├── test_hook.py
│   └── test_sav.py
├── test_data/                      # Test datasets for various sequencers
│   ├── HiSeq3000/
│   ├── MiSeq/
│   ├── MiSeqI100/
│   ├── NextSeq500/
│   ├── NextSeq2000/
│   ├── NovaSeq6000/
│   └── NovaSeqX/
├── Dockerfile                      # Multi-arch container extending ghcr.io/multiqc/multiqc
├── .devcontainer/                  # VS Code devcontainer configuration
├── .github/
│   ├── renovate.json               # Renovate dependency & container automation
│   └── workflows/                  # CI/CD workflows
│       ├── docker.yaml             # Multi-arch GHCR Docker build & publish
│       ├── lint.yaml               # Pre-commit linting workflow
│       ├── linux.yaml              # Typecheck, unit tests & sequencer matrix
│       └── publish.yaml            # PyPI trusted-publishing workflow
├── pyproject.toml                  # Project configuration and dependencies
├── .pre-commit-config.yaml         # Pre-commit hooks configuration
├── .prettierrc.js                  # Prettier formatter config
└── .prettierignore                 # Prettier exclusions
```

## Development Setup

```bash
# Install in development mode with dev dependencies
pip install -e ".[dev]"

# Install pre-commit hooks
pre-commit install

# Or use pixi (installs dev extras too)
pixi install
```

## Common Commands

```bash
# Run unit & integration tests
python -m unittest discover -s tests -v
# or via pixi:
pixi run test

# Run static type checking
mypy multiqc_sav tests
# or: pixi run typecheck

# Run linting and formatting checks
ruff check .
ruff format --check .
# or: pixi run lint

# Auto-fix linting and formatting issues
ruff check --fix .
ruff format .

# Run prettier on markdown/yaml/json
prettier --check "**/*.{md,yaml,yml,json}"

# Run MultiQC strict tests across all 7 sequencer datasets
for ds in MiSeq MiSeqI100 HiSeq3000 NextSeq500 NextSeq2000 NovaSeq6000 NovaSeqX; do
  multiqc --strict --no-version-check -m SAV "test_data/$ds" -o "test_output/$ds"
done

# Run all pre-commit hooks
pre-commit run --all-files
```

## Code Style Guidelines

- **Line length**: 120 characters
- **Python version**: `>=3.10, !=3.14.1` (CI tested on Python 3.10 and 3.14)
- **Formatting**: Ruff (`ruff format`) for Python; Prettier for Markdown, YAML, JSON
- **Lint rules**: `E`, `F`, `W`, `I`, `UP`, `SIM` (`E501` ignored)
- **Typing**: Strict type annotations verified with `mypy multiqc_sav tests`

## MultiQC Module Architecture

### Plugin Registration

The plugin uses entry points in `pyproject.toml`:

```toml
[project.entry-points."multiqc.hooks.v1"]
before_config = "multiqc_sav.multiqc_sav:sav_execution_start"
config_loaded = "multiqc_sav.multiqc_sav:sav_config_loaded"

[project.entry-points."multiqc.modules.v1"]
SAV = "multiqc_sav.modules.sav.sav:SAVModule"
```

### Hook System

`multiqc_sav.py` provides two MultiQC v1 hooks:

- `sav_execution_start()` (`before_config`):
  - Logs `multiqc_sav.__version__`
  - Idempotently registers `SAV` (with `module_tag`: `DNA`, `RNA`, `BCL`, `Demultiplex`) in `top_modules` and `module_order`
  - Configures shared `RunInfo.xml` search patterns (`SAV/RunInfo` and `bclconvert/runinfo`)
- `sav_config_loaded()` (`config_loaded`):
  - Runs after user configs and CLI `-m`/`-e` options are loaded
  - Appends `"interop"` to `config.exclude_modules` on default runs so `SAV` supersedes built-in `interop`, while preserving `-m interop`, `-e SAV`, and explicit module selections without mutating `config.avail_modules`

### Main Module

`modules/sav/sav.py` defines `SAVModule(BaseMultiqcModule)` and pure extraction/plotting helpers:

- **Discovery**: Locates `RunInfo.xml` alongside `InterOp/*.bin` (`filecontents=False`), derives run names from run directories, applies `ignore_samples`, and scopes multi-run anchors/IDs/titles uniquely
- **Summaries**: Single-pass `py_interop_summary.summarize_run_metrics` feeding Read/Lane summary tables, non-inflated Clusters/Reads per lane bargraphs, and General Statistics (including computed `% Pf`)
- **Q-score plots**: Properly oriented Q-score heatmap (`cycles` on X, `Q-scores` on Y, 1-based, non-sample axes) and Q-score histogram using InterOp's native Y-axis unit (`million`/`billion`) with non-overlapping RTA4 bins
- **Imaging plots**: `plot_by_cycle` Intensity per Cycle across all channel chemistries, lossless 1-trace-per-lane interactive Plotly `% PF vs % Occupied` scatter, and interactive flowcell tile intensity maps in `modules/sav/flowcell.py`

## Supported Sequencers

- MiSeq
- MiSeq i100
- HiSeq 3000/4000
- NextSeq 500/550
- NextSeq 1000/2000
- NovaSeq 6000
- NovaSeq X/X Plus

## Key Dependencies

- `interop>=1.7.0,<2` - Illumina InterOp Python API for reading binary metrics
- `multiqc>=1.32` - MultiQC framework (Bootstrap 5 + bundled Plotly.js)
- `pandas` - Flowcell imaging aggregation
- `numpy` - Numerical buffers for InterOp heatmaps

## Testing & CI/CD

- **Tests workflow** (`linux.yaml`): Runs `mypy`, `python -m unittest discover -s tests -v`, all 7 sequencer datasets with `multiqc --strict -m SAV` (asserting both `multiqc_report.html` and `multiqc_data/multiqc_sav.txt`), multi-run report validation, and `--ignore-samples "*"` on Python 3.10 and 3.14
- **Lint workflow** (`lint.yaml`): Runs pre-commit hooks (`ruff-check`, `ruff-format`, `prettier`, standard hygiene checks)
- **Docker workflow** (`docker.yaml`): Builds and publishes multi-arch (`linux/amd64`, `linux/arm64`) images to `ghcr.io/multiqc/multiqc_sav`
- **Publish workflow** (`publish.yaml`): Validates release tag vs `pyproject.toml` version, runs `twine check`, and publishes to PyPI via trusted publishing
