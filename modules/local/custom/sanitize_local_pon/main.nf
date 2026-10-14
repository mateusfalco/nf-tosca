process SANITIZE_LOCAL_PON {
    tag "Sanitize_Local_PoN"
    label 'process_low'

    // One-time sanitization of a user-supplied local Panel of Normals
    // (params.pon_local -- e.g. one produced by `--mode build_pon`). Cached
    // alongside the default PoN's sanitized copy but under a DISTINCT
    // filename prefix (so pointing a run at a local PoN never clobbers the
    // storeDir-cached default, pon.canonical.vcf.gz) -- both stay
    // available, switched purely by whether --pon_local is set.
    // Clear params.ref_cache_dir manually to force a rebuild.
    //
    // storeDir caches purely on OUTPUT filename, not input content -- same
    // trap found and fixed in SANITIZE_LOCAL_GNOMAD_V4 (2026-09-20, see
    // that module's comment and docs/next-accuracy-frontiers-2026-09.md):
    // a fixed "pon.local.canonical.vcf.gz" name would silently reuse a
    // stale sanitized output if --pon_local ever points at a *different*
    // file across runs sharing the same ref_cache_dir. ${prefix} is
    // derived from the source path string (src_path, known at
    // workflow-definition time), not from pon_vcf.name, for the same
    // reason documented there (basename alone collides across directories).
    //
    // This is the local-file counterpart to FETCH_GATK_VCFS + PREPARE_VCFS's
    // PoN path: FETCH_GATK_VCFS downloads via aria2c, which has no `file://`
    // support, so a local PoN cannot go through --pon_url. It is sanitized
    // here with byte-for-byte the same chr-name canonicalization awk that
    // PREPARE_VCFS applies to the default PoN.
    storeDir "${params.ref_cache_dir}/sanitized_vcfs"

    conda "bioconda::samtools=1.9"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.9--h10a08f8_12' :
        'quay.io/biocontainers/samtools:1.9--h10a08f8_12' }"

    input:
    tuple path(pon_vcf), val(src_path)

    output:
    tuple path("${prefix}.local.canonical.vcf.gz"), path("${prefix}.local.canonical.vcf.gz.tbi"), emit: pon
    path "versions.yml"                                                                          , emit: versions

    script:
    prefix = src_path.replaceAll(/\.vcf\.gz$/, '').replaceAll(/[^A-Za-z0-9_.-]/, '_')
    """
    # Same canonicalization as PREPARE_VCFS's PoN step: keep header lines +
    # records on chr1-22,X,Y,M only. Always re-tabix -- the awk pass can drop
    # records, so a pre-existing index would no longer match.
    echo "Sanitizing local Panel of Normals (${pon_vcf})..."
    bgzip -cd ${pon_vcf} | awk -F'\\t' '/^#/ || \$1 ~ /^chr([1-9]|1[0-9]|2[0-2]|[XYM])\$/' | bgzip -@ ${task.cpus} -c > ${prefix}.local.canonical.vcf.gz
    tabix -p vcf ${prefix}.local.canonical.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        htslib: \$(bgzip --version | head -n 1 | awk '{print \$2}')
    END_VERSIONS
    """
}
