# ghcr.io/<owner>/tosca-ref-tools:<tag>
#
# Small Debian image with network + archive tools, used by the reference-
# preparation modules that need more than bcftools/samtools: aria2 (parallel
# multi-source download, used by FETCH_GATK_VCFS/FETCH_OSF/PREPARE_FASTA for
# the dbSNP/PoN/gnomAD/contam/Mills VCFs and the GRCh38.d1.vd1 FASTA), wget
# (PREPARE_VEP_CACHE's single-URL Ensembl cache tarball), gawk (BED/VCF
# text wrangling in PREPARE_TARGET_BED/FETCH_OSF/PREPARE_FASTA/
# FETCH_GATK_VCFS), tar (unpacking the VEP cache), procps (Nextflow needs
# `ps` in every container to collect task metrics -- Debian slim ships
# none).
#
# Replaces the old `mlfalco/nexus-6-tosca:latest` Docker Hub image (no
# Dockerfile ever committed, unpinned :latest tag -- found 2026-10-06
# auditing container reproducibility; see docs/USER_MANUAL.md and
# CHANGELOG.md). Built to match that image's package set exactly (apt
# history: aria2, wget, ca-certificates, gawk, procps on debian:bookworm)
# so swapping the five modules' container directive over is a pure
# infrastructure change, not an input/behavior change.
#
# Build + push (CI does this on changes to containers/ref-tools/**):
#   docker build -t ghcr.io/<owner>/tosca-ref-tools:1 containers/ref-tools
#   docker push  ghcr.io/<owner>/tosca-ref-tools:1

FROM debian:bookworm-slim

RUN apt-get update \
 && apt-get install -y --no-install-recommends \
        aria2 \
        wget \
        ca-certificates \
        gawk \
        tar \
        procps \
 && rm -rf /var/lib/apt/lists/* \
 && aria2c --version | head -n1 \
 && wget --version | head -n1 \
 && gawk --version | head -n1 \
 && tar --version | head -n1 \
 && ps --version

# Nextflow overrides the entrypoint with its own wrapper; nothing to set here.
