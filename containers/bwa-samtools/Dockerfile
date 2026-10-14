# bwa 0.7.15 + samtools 1.9 in one image -- BWA_MEM_SORT pipes `bwa mem |
# samtools sort` and no upstream image carries both at these GDC-parity
# versions. Published to ghcr.io/mateusfalco/tosca-bwa-samtools:0.7.15-1.9
# (public). Replaces the local-only `tosca-local/bwa-samtools` tag so
# -profile docker / singularity work on a fresh machine.
FROM mambaorg/micromamba:1.5.8
USER root
# procps: Nextflow runs `ps` to collect per-task metrics for the trace/report
RUN apt-get update && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER
RUN micromamba install -y -n base -c conda-forge -c bioconda \
        bwa=0.7.15 samtools=1.9 \
    && micromamba clean --all --yes
ENV PATH=/opt/conda/bin:$PATH
