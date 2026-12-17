"""
MultiQC SAV Plugin

Adds InterOp-based visualizations to the core SAV module, providing
detailed sequencing metrics similar to Illumina's Sequencing Analysis
Viewer application.
"""

import importlib.metadata

try:
    __version__ = importlib.metadata.version("multiqc_sav")
except importlib.metadata.PackageNotFoundError:
    __version__ = "0.0.0"
