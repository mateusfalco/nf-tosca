# ghcr.io/<owner>/tosca-fetch:<tag>
#
# Small image used only by modules/local/custom/fetch_ref_bundle/main.nf to
# pull the pre-built reference OCI artifacts from GHCR and decompress them.
# Carries: oras (fetches the manifest -- the list of blob digests -- for a
# tag), jq (parses that manifest), curl (downloads each blob part as one
# HTTP/1.1 stream; parts are pulled in parallel -- see the module for why
# not `oras pull`), zstd (parallel decompression), tar, bash, coreutils,
# procps (Nextflow needs `ps` in every container to collect task metrics;
# Debian slim ships none, Alpine got it free from busybox).
#
# Debian, not Alpine: the earlier design re-bgzipped a bundle at fetch time
# and needed htslib, which Alpine's apk repos don't carry. That's gone now
# (all bundles ship as-is), but Debian stays -- its curl/zstd are current
# and it's a known-good base.
#
# Build + push (CI does this on changes to containers/fetch/**):
#   docker build -t ghcr.io/<owner>/tosca-fetch:1 containers/fetch
#   docker push  ghcr.io/<owner>/tosca-fetch:1

FROM debian:bookworm-slim

ARG ORAS_VERSION=1.2.0
ARG TARGETARCH=amd64

RUN apt-get update \
 && apt-get install -y --no-install-recommends \
        tar \
        zstd \
        curl \
        ca-certificates \
        procps \
        jq \
        coreutils \
 && rm -rf /var/lib/apt/lists/* \
 && curl -fsSL "https://github.com/oras-project/oras/releases/download/v${ORAS_VERSION}/oras_${ORAS_VERSION}_linux_${TARGETARCH}.tar.gz" \
      | tar -xz -C /usr/local/bin oras \
 && chmod +x /usr/local/bin/oras \
 && oras version \
 && zstd --version \
 && curl --version | head -n1 \
 && jq --version \
 && ps --version

# Nextflow overrides the entrypoint with its own wrapper; nothing to set here.
