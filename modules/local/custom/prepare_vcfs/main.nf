process PREPARE_VCFS {
    tag "Sanitize_VCFs"
    label 'process_medium'
    
    // One-time sanitization: cached outside work/ so it survives work/ cleanup.
    // Clear params.ref_cache_dir manually to force a rebuild.
    storeDir "${params.ref_cache_dir}/sanitized_vcfs"

    // Imagem focada em processamento htslib puro
    conda "bioconda::samtools=1.9"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.9--h10a08f8_12' :
        'quay.io/biocontainers/samtools:1.9--h10a08f8_12' }"

    input:
    path dbsnp_vcf
    path pon_vcf
    path pon_tbi
    path gnomad_vcf
    path gnomad_tbi
    path contam_vcf
    path contam_tbi
    path mills_vcf
    path mills_tbi

    output:
    tuple path("dbsnp.canonical.vcf.gz"), path("dbsnp.canonical.vcf.gz.tbi")   , emit: dbsnp
    tuple path("pon.canonical.vcf.gz"), path("pon.canonical.vcf.gz.tbi")       , emit: pon
    tuple path("gnomad.canonical.vcf.gz"), path("gnomad.canonical.vcf.gz.tbi") , emit: gnomad
    tuple path("contam.canonical.vcf.gz"), path("contam.canonical.vcf.gz.tbi") , emit: contam
    tuple path("mills.canonical.vcf.gz"), path("mills.canonical.vcf.gz.tbi")   , emit: mills

    path "versions.yml"                                                        , emit: versions

    script:
    """
    # 1. Sanitize dbSNP
    echo "Sanitizing dbSNP..."
    bgzip -cd ${dbsnp_vcf} | awk -F'\\t' '/^#/ || \$1 ~ /^chr([1-9]|1[0-9]|2[0-2]|[XYM])\$/' | bgzip -@ ${task.cpus} -c > dbsnp.canonical.vcf.gz
    tabix -p vcf dbsnp.canonical.vcf.gz

    # 2. Sanitize Panel of Normals (PoN)
    echo "Sanitizing Panel of Normals (PoN)..."
    bgzip -cd ${pon_vcf} | awk -F'\\t' '/^#/ || \$1 ~ /^chr([1-9]|1[0-9]|2[0-2]|[XYM])\$/' | bgzip -@ ${task.cpus} -c > pon.canonical.vcf.gz
    tabix -p vcf pon.canonical.vcf.gz

    # 3. Sanitize GnomAD
    echo "Sanitizing GnomAD..."
    bgzip -cd ${gnomad_vcf} | awk -F'\\t' '/^#/ || \$1 ~ /^chr([1-9]|1[0-9]|2[0-2]|[XYM])\$/' | bgzip -@ ${task.cpus} -c > gnomad.canonical.vcf.gz
    tabix -p vcf gnomad.canonical.vcf.gz

    # 4. Sanitize Contamination VCF (small_exac)
    echo "Sanitizing Contamination VCF (small_exac)..."
    bgzip -cd ${contam_vcf} | awk -F'\\t' '/^#/ || \$1 ~ /^chr([1-9]|1[0-9]|2[0-2]|[XYM])\$/' | bgzip -@ ${task.cpus} -c > contam.canonical.vcf.gz
    tabix -p vcf contam.canonical.vcf.gz

    # 5. Sanitize Mills & 1000G gold-standard indels (BQSR known-sites)
    echo "Sanitizing Mills & 1000G gold-standard indels..."
    bgzip -cd ${mills_vcf} | awk -F'\\t' '/^#/ || \$1 ~ /^chr([1-9]|1[0-9]|2[0-2]|[XYM])\$/' | bgzip -@ ${task.cpus} -c > mills.canonical.vcf.gz
    tabix -p vcf mills.canonical.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        htslib: \$(bgzip --version | head -n 1 | awk '{print \$2}')
    END_VERSIONS
    """
}
