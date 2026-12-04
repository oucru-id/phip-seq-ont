# Image for the phippery-based steps of phip-seq-ont.
#
# Why this exists: phippery is not packaged in bioconda, so there is no
# BioContainer for it, and the upstream image (quay.io/matsengrp/phip-flow)
# cannot run `phippery merge` -- its CLI imports a name that is missing from
# the phippery version installed in it:
#
#   ImportError: cannot import name 'id_coordinate_from_query'
#               from 'phippery.utils'
#
# The versions below are the ones that produced the existing results, so
# pinning them keeps outputs comparable while making the environment explicit
# instead of depending on whatever happens to be installed on the host.
#
# Build and tag:
#   docker build -t phip-seq-ont:2.0.0dev .
#
# Every other tool (bowtie2, samtools, edgeR/BEER) comes from a pinned
# BioContainer, declared per process in nextflow.config.

FROM python:3.12-slim

LABEL org.opencontainers.image.title="phip-seq-ont" \
      org.opencontainers.image.source="https://github.com/oucru-id/phip-seq-ont" \
      org.opencontainers.image.licenses="MIT"

# gzip is used by the export steps, procps provides the ps that Nextflow needs
# to record task metrics.
RUN apt-get update \
    && apt-get install -y --no-install-recommends gzip procps ca-certificates \
    && rm -rf /var/lib/apt/lists/*

RUN pip install --no-cache-dir \
        phippery==1.3.1 \
        pandas==2.2.3 \
        numpy==2.2.4 \
        scipy==1.15.2 \
        statsmodels==0.14.4 \
        xarray==2025.3.1 \
        plotly==6.1.1

# Fail the build rather than a pipeline run if the CLI is not importable.
RUN phippery --help > /dev/null && python3 -c "import pandas, numpy, scipy, statsmodels, xarray, plotly"

CMD ["bash"]
