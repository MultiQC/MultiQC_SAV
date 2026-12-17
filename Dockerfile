FROM ghcr.io/multiqc/multiqc:v1.35

LABEL org.opencontainers.image.source="https://github.com/MultiQC/MultiQC_SAV" \
      org.opencontainers.image.description="MultiQC with the MultiQC_SAV Illumina InterOp plugin" \
      org.opencontainers.image.licenses="MIT"

USER root

RUN --mount=type=bind,source=multiqc_sav,target=/usr/src/multiqc_sav/multiqc_sav \
    --mount=type=bind,source=pyproject.toml,target=/usr/src/multiqc_sav/pyproject.toml \
    --mount=type=bind,source=README.md,target=/usr/src/multiqc_sav/README.md \
    --mount=type=bind,source=LICENSE,target=/usr/src/multiqc_sav/LICENSE \
    pip install --no-cache-dir /usr/src/multiqc_sav \
    && rm -rf /usr/src/multiqc_sav/build /usr/src/multiqc_sav/*.egg-info \
    && find /usr/local/lib/python* -type d -name "__pycache__" -prune -exec rm -rf {} +

USER multiqc
WORKDIR /home/multiqc

RUN multiqc --version && python -c "import interop, multiqc_sav; print(multiqc_sav.__version__)"

CMD ["multiqc", "--help"]
