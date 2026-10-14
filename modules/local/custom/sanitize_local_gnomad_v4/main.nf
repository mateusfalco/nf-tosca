process SANITIZE_LOCAL_GNOMAD_V4 {
    tag "Sanitize_Local_gnomAD_v4"
    label 'process_low'

    // One-time sanitization of a user-supplied gnomAD v4 AF-only germline
    // resource (--gnomad_v4_local -- e.g. one produced by
    // scripts/build_gnomad_v4_resource.sh). storeDir caches purely on
    // OUTPUT filename, not input content -- so the output name embeds the
    // input path (via ${prefix} below) rather than a fixed
    // "gnomad_v4.local.canonical.vcf.gz". Without this, pointing
    // --gnomad_v4_local at a *different* file (e.g. while iterating on the
    // resource build) silently reuses a stale sanitized output from a
    // previous, different input -- hit for real on 2026-09-13/14 when an
    // AC0/AS_VQSR filtering fix to the source file was masked by exactly
    // this storeDir behavior. See docs/next-accuracy-frontiers-2026-09.md.
    //
    // ${prefix} must be derived from the *source path string* (src_path,
    // a plain val known at workflow-definition time), NOT from
    // gnomad_v4_vcf.name -- basename alone collides whenever two distinct
    // inputs share a filename in different directories, e.g.
    // ref_cache/gnomad_v4/gnomad.v4.1.af_only.hg38.vcf.gz (exomes release,
    // closed negative) vs ref_cache/gnomad_v4_joint/gnomad.v4.1.af_only.hg38.vcf.gz
    // (joint release) -- both named identically by
    // scripts/build_gnomad_v4_resource.sh regardless of --release. Hit for
    // real on 2026-09-20: a --gnomad_v4_mask run against the joint
    // resource silently reused a stale 9.2MB chr21-only smoke-test
    // sanitized output cached under the same basename-only key.
    storeDir "${params.ref_cache_dir}/sanitized_vcfs"

    conda "bioconda::samtools=1.9"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.9--h10a08f8_12' :
        'quay.io/biocontainers/samtools:1.9--h10a08f8_12' }"

    input:
    tuple path(gnomad_v4_vcf), val(src_path)

    output:
    tuple path("${prefix}.local.canonical.vcf.gz"), path("${prefix}.local.canonical.vcf.gz.tbi"), emit: gnomad
    path "versions.yml"                                                                          , emit: versions

    script:
    prefix = src_path.replaceAll(/\.vcf\.gz$/, '').replaceAll(/[^A-Za-z0-9_.-]/, '_')
    """
    # Same canonicalization convention as PREPARE_VCFS/SANITIZE_LOCAL_PON:
    # keep header lines + records on chr1-22,X,Y,M only. Always re-tabix.
    echo "Sanitizing local gnomAD v4 resource (${gnomad_v4_vcf})..."
    bgzip -cd ${gnomad_v4_vcf} | awk -F'\\t' '/^#/ || \$1 ~ /^chr([1-9]|1[0-9]|2[0-2]|[XYM])\$/' | bgzip -@ ${task.cpus} -c > ${prefix}.local.canonical.vcf.gz
    tabix -p vcf ${prefix}.local.canonical.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        htslib: \$(bgzip --version | head -n 1 | awk '{print \$2}')
    END_VERSIONS
    """
}
