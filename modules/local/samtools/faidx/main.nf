process SAMTOOLS_FAIDX {
    label 'process_low'

    // One-time index build: cached outside work/, keyed on the reference fasta.
    // Clear params.ref_cache_dir manually to force a rebuild.
    storeDir "${params.ref_cache_dir}/fasta"

    conda "bioconda::samtools=1.9"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.9--h10a08f8_12' :
        'community.wave.seqera.io/library/samtools:1.9--18a7ada3f74b8c95' }"

    input:
    path fasta

    output:
    path "*.fai"        , emit: fai
    path "versions.yml" , emit: versions

    script:
    """
    samtools faidx ${fasta}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """
}
