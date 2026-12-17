<h1>
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://github.com/MultiQC/MultiQC_SAV/raw/main/docs/images/MultiQC_logo_darkbg.png">
  <source media="(prefers-color-scheme: light)" srcset="https://github.com/MultiQC/MultiQC_SAV/raw/main/docs/images/MultiQC_logo.png">
  <img src="https://github.com/MultiQC/MultiQC_SAV/raw/main/docs/images/MultiQC_logo.png" alt="MultiQC">
</picture>
</h1>

![Build status](https://github.com/MultiQC/MultiQC_SAV/actions/workflows/linux.yaml/badge.svg)
[![PyPI version](https://img.shields.io/pypi/v/multiqc-sav.svg)](https://pypi.org/project/multiqc-sav/)
[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](https://bioconda.github.io/recipes/multiqc_sav/README.html)
[![Anaconda-Server Badge](https://anaconda.org/bioconda/multiqc_sav/badges/downloads.svg)](https://anaconda.org/bioconda/multiqc_sav)
[![Anaconda-Server Badge](https://anaconda.org/bioconda/multiqc_sav/badges/latest_release_date.svg)](https://anaconda.org/bioconda/multiqc_sav)
[![Anaconda-Server Badge](https://anaconda.org/bioconda/multiqc_sav/badges/version.svg)](https://anaconda.org/bioconda/multiqc_sav)

**MultiQC_SAV is a plugin for MultiQC, leveraging the [InterOp Python API](https://github.com/Illumina/interop) to generate the most used tables and graphs from the Illumina SAV.**

For more information about MultiQC, see [https://multiqc.info](https://multiqc.info).

For more information about Illumina SAV, see [the Illumina support page](https://support.illumina.com/sequencing/sequencing_software/sequencing_analysis_viewer_sav/downloads.html).

## Description

The MultiQC_SAV plugin parses the InterOp files in an Illumina sequencer output directory and generates tables and graphs of the most important sequencing run QC metrics, including read and lane summaries, Q-score heatmaps and histograms, per-cycle intensities, `% PF vs % Occupied` scatter plots, and interactive flowcell per-tile intensity maps.

## Example

An example report can be found [here](https://github.com/MultiQC/MultiQC_SAV/blob/main/docs/example/NextSeq500_report.html).

## Installation

This plugin can be installed using any of the following methods:

- Using `pip`:

```bash
pip install multiqc_sav
```

- Using `conda` / `mamba`:

```bash
conda install -c bioconda multiqc_sav
```

- Using Docker (pre-built multi-arch image with MultiQC + MultiQC_SAV):

```bash
docker pull ghcr.io/multiqc/multiqc_sav:latest
```

- From source:

```bash
git clone https://github.com/MultiQC/MultiQC_SAV.git
cd MultiQC_SAV
pip install .
```

## Usage

This plugin adds the `SAV` QC module and searches for `RunInfo.xml` alongside an `InterOp/*.bin` directory. No special parameters are needed.

### Required files

The Illumina run directory should follow the standard sequencer output structure:

```bash
illumina_dir
├── InterOp
│   └── *.bin
├── RunInfo.xml
└── RunParameters.xml  # optional
```

### Contributors

- Matthias De Smet [@matthdsm](https://github.com/matthdsm), [@CenterForMedicalGeneticsGhent](https://github.com/CenterForMedicalGeneticsGhent)
