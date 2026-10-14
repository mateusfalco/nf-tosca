process FETCH_REF_BUNDLE {
    tag "${bundle_name}"
    label 'process_low'   // 2 cpus; the work is `zstd -d` + untar, both light

    // The three bundles (genome / gatk-vcfs / vep) are separate aliases, so
    // they download concurrently -- each pulling params.fetch_parallelism
    // parts (below). Total concurrent streams = 3 x fetch_parallelism
    // (default 9). ~16 collapsed a thin/flaky link in testing; if that
    // happens, drop --fetch_parallelism to 2.

    // One-time pull + decompress: cached outside work/ so it survives work/
    // cleanup, exactly like the URL-path FETCH_*/PREPARE_* modules. Clear
    // params.ref_cache_dir (or just this bundle's subdir) to force a refetch.
    storeDir "${params.ref_cache_dir}/bundles/${bundle_name}"

    // Needs `oras` (fetches the manifest) + `jq` (parses it) + `curl`
    // (downloads each blob part) + `zstd` + `tar`.
    // -profile docker/singularity: the tiny purpose-built image
    // (containers/fetch/Dockerfile). -profile conda: the same tools from
    // conda-forge.
    conda "conda-forge::oras=1.2.1 conda-forge::jq=1.7.1 conda-forge::zstd conda-forge::curl"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://' + params.fetch_container :
        params.fetch_container }"

    // Whole-task retry (fresh work dir) if the in-script download loop is
    // also exhausted -- the base.config errorStrategy only covers OOM/kill.
    errorStrategy { task.attempt <= 3 ? 'retry' : 'finish' }
    maxRetries 3

    input:
    val artifact_ref     // full OCI ref, e.g. ghcr.io/<owner>/tosca-ref-genome:GRCh38.d1.vd1-v1
    val bundle_name      // 'genome' | 'gatk-vcfs' | 'vep' -- names the storeDir subdir + tag

    output:
    path "out"          , emit: dir
    path "versions.yml" , emit: versions

    script:
    """
    set -euo pipefail

    # ====================================================================
    # Download the bundle: N chunked blobs, in parallel, sha-verified.
    #
    # NOT `oras pull`: its Go HTTP/2 client throws "stream error ...
    # PROTOCOL_ERROR; received from peer" mid-blob on some network paths,
    # and it cannot resume -- every drop restarts from zero. NOT `aria2c
    # -x16`: range-request reassembly silently corrupted the blob in
    # testing.
    #
    # `oras manifest fetch` lists the parts (each pushed as its own OCI
    # layer, titled bundle.tar.zst.part.NNN -- see build_ref_bundles.sh).
    # Each part is pulled with `curl -fL` (follow redirects), PARTS IN
    # PARALLEL. GHCR serves a part-sized blob as a 307 to Azure Blob
    # Storage -- which is stable and supports Range -- so `-C -` resumes a
    # dropped part; only huge (>~4 GB) blobs get proxied inline, which is
    # why the bundle is chunked in the first place. `--http1.1` avoids the
    # HTTP/2 PROTOCOL_ERROR on the GHCR hop. Each part is verified against
    # its layer digest; the reassembly is verified against the
    # org.tosca.bundle.sha256 annotation.
    # ====================================================================
    ref='${artifact_ref}'
    reg="\${ref%%/*}"                    # ghcr.io
    repo_tag="\${ref#*/}"                # owner/name:tag[@sha256:digest]
    repo="\${repo_tag%%:*}"              # owner/name -- first ':' is the tag
                                          # separator; %% (longest match) is
                                          # required so a digest-pinned ref
                                          # (owner/name:tag@sha256:...), which
                                          # has a second ':' inside the
                                          # digest, doesn't truncate repo at
                                          # the wrong colon.

    manifest=\$(oras manifest fetch "\$ref" --no-tty)
    full_sha=\$(echo "\$manifest" | jq -r '.annotations["org.tosca.bundle.sha256"] // empty')
    echo "\$manifest" | jq -r \
        '.layers[] | [.annotations["org.opencontainers.image.title"], .digest, .size] | @tsv' \
        | sort > parts.list
    n=\$(wc -l < parts.list)
    [ "\$n" -ge 1 ] || { echo "bundle ${bundle_name}: no parts in manifest for \$ref" >&2; exit 1; }
    echo "bundle ${bundle_name}: \$n part(s), target sha256 \${full_sha:-<none>}"

    export reg repo
    get_token() {
        curl -fsS "https://\${reg}/token?scope=repository:\${repo}:pull&service=\${reg}" | jq -r .token
    }
    fetch_part() {
        # \$1 title  \$2 digest  \$3 size
        want="\${2#sha256:}"; out="parts/\$1"; a=0
        while [ "\$a" -lt 20 ]; do
            a=\$((a + 1))
            # ONE plain attempt per loop -- NO curl --retry (it can restart a
            # -o file from 0 on its internal retry, losing progress). -C -
            # resumes the on-disk partial; -L follows GHCR's 307 to Azure
            # (Range-capable), and a fresh redirect each loop gives a fresh
            # signed URL. --speed-limit/-time kills a stalled stream in 60 s
            # so the loop can re-resume instead of hanging on --max-time.
            curl --http1.1 -fL -C - -sS --connect-timeout 30 --max-time 3600 \
                 --speed-limit 5120 --speed-time 60 \
                 -H "Authorization: Bearer \$(get_token)" -o "\$out" \
                 "https://\${reg}/v2/\${repo}/blobs/\$2" || true
            cur=\$(stat -c%s "\$out" 2>/dev/null || echo 0)
            if [ "\$cur" -lt "\$3" ]; then
                [ \$((a % 5)) -eq 0 ] && echo "  part \$1: \$cur/\$3 (attempt \$a)" >&2
                sleep 3; continue
            fi
            if [ "\$cur" -gt "\$3" ] || [ "\$(sha256sum "\$out" | cut -d' ' -f1)" != "\$want" ]; then
                echo "  part \$1: bad (size \$cur) -- restart" >&2
                rm -f "\$out"; sleep 3; continue
            fi
            return 0
        done
        echo "  part \$1: failed after \$a attempts" >&2
        return 1
    }
    export -f get_token fetch_part

    mkdir -p parts
    # -P: concurrent part downloads (params.fetch_parallelism, default 3).
    # 3 keeps each stream usable on a bandwidth-constrained flaky path; 6-8
    # saturates a fat link. 16 collapsed a ~6 MB/s link in testing.
    xargs -a parts.list -P ${params.fetch_parallelism} -L1 bash -c 'fetch_part "\$@"' _ \
        || { echo "bundle ${bundle_name}: one or more parts failed to download" >&2; exit 1; }

    # Reassemble in title order (parts.list is sorted; 3-digit suffixes).
    cut -f1 parts.list | sed 's#^#parts/#' | tr '\\n' '\\0' | xargs -0 cat > bundle.tar.zst
    rm -rf parts parts.list
    if [ -n "\$full_sha" ]; then
        got=\$(sha256sum bundle.tar.zst | cut -d' ' -f1)
        [ "\$got" = "\$full_sha" ] || { echo "bundle ${bundle_name}: reassembled sha256 \$got != \$full_sha" >&2; exit 1; }
        echo "bundle ${bundle_name}: reassembled sha256 verified"
    fi

    mkdir -p out
    # -T0 uses every core; --long=31 lifts the window limit so archives built
    # with `zstd --long` decompress. `tar` streams straight out of zstd.
    zstd -d -T0 --long=31 -c bundle.tar.zst | tar -x -C out

    # Do NOT keep the archive: only 'out/' is declared as output, so storeDir
    # caches just the extracted tree.
    rm -f bundle.tar.zst

    # No per-bundle post-processing: all three bundles ship in the exact
    # form downstream expects (genome = FASTA + indexes; gatk-vcfs = the
    # sanitized BGZF .vcf.gz + .tbi; vep = the gzipped cache tree), so
    # `zstd -d | tar -x` above is the whole job. See scripts/build_ref_bundles.sh.

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        oras: \$(oras version | awk '/^Version:/ {print \$2}')
        zstd: \$(zstd --version | sed 's/.*v//; s/,.*//')
        curl: \$(curl --version | head -n1 | awk '{print \$2}')
        jq: \$(jq --version | sed 's/jq-//')
    END_VERSIONS
    """
}
