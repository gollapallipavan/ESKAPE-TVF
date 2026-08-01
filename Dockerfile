# Dockerfile -- ESKAPE-TVF
#
# Builds a container with the Python side of the pipeline installed and
# runnable. NCBI BLAST+ is included so --ttd-db/--human-db real runs work
# without any extra host setup; InterProScan is NOT bundled (it is a large,
# separately-licensed Java tool that sits upstream of Script S1 -- see
# README.md "Running for real").
#
# Build:
#   docker build -t eskape-tvf:0.1.0 .
#
# Smoke test (bundled synthetic data, no external tools/network needed):
#   docker run --rm eskape-tvf:0.1.0 eskape-tvf selftest
#
# Real run (mount your genome/database directories in):
#   docker run --rm -v /data/eskape_tvf:/data eskape-tvf:0.1.0 \
#       eskape-tvf run-all --config /data/config.full6.yaml --genome S_aureus --outdir /data/results
#
# HPC / shared systems: convert to a rootless Apptainer image instead of
# running Docker directly --
#   apptainer build eskape-tvf.sif docker-daemon://eskape-tvf:0.1.0

FROM python:3.12-slim

LABEL org.opencontainers.image.title="eskape-tvf"
LABEL org.opencontainers.image.description="ESKAPE-TVF: reconstructed pipeline for mapping the ESKAPE pathogen vulnerabilome"
LABEL org.opencontainers.image.licenses="MIT"

ENV DEBIAN_FRONTEND=noninteractive \
    PIP_NO_CACHE_DIR=1

RUN apt-get update && apt-get install -y --no-install-recommends \
        ncbi-blast+ \
        build-essential \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt/eskape-tvf
COPY . /opt/eskape-tvf

RUN pip install --no-cache-dir .

# Verify the install works on this image at build time.
RUN eskape-tvf selftest

ENTRYPOINT ["eskape-tvf"]
CMD ["--help"]
