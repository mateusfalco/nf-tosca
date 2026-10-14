process GATK_MERGEMUTECTSTATS {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::gatk4=4.2.4.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gatk4:4.2.4.1--ea4f015c593d8235' :
        'community.wave.seqera.io/library/gatk4:4.2.4.1--ea4f015c593d8235' }"

    input:
    tuple val(meta), path(stats)

    output:
    tuple val(meta), path("*.merged.vcf.gz.stats"), emit: stats
    path "versions.yml"                            , emit: versions

    script:
    def args      = task.ext.args ?: ''
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def stats_cmd = stats.collect { "-stats ${it}" }.join(' ')
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072

    """
    gatk --java-options "-Xmx${avail_mem}M" MergeMutectStats \\
        ${stats_cmd} \\
        ${args} \\
        -O ${prefix}.merged.vcf.gz.stats

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """
}
