process GATK_APPLYBQSR {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::gatk4=4.2.4.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gatk4:4.2.4.1--ea4f015c593d8235' :
        'community.wave.seqera.io/library/gatk4:4.2.4.1--ea4f015c593d8235' }"

    input:
    tuple val(meta), path(bam), path(bai), path(interval_shard), path(recal_table)
    path fasta
    path fai
    path dict

    output:
    tuple val(meta), path("*.bqsr.bam"), emit: bam
    path "versions.yml"                , emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Shard-unique filename: multiple shards for the same sample must not
    // collide when staged together for SAMTOOLS_MERGE_SORT.
    def shard  = interval_shard.baseName

    def avail_mem = 3072
    if (!task.memory) {
        log.info '[GATK ApplyBQSR] Available memory not known - defaulting to 3GB.'
    } else {
        avail_mem = (task.memory.mega * 0.8).intValue()
    }

    """
    gatk --java-options "-Xmx${avail_mem}M" ApplyBQSR \\
        -I $bam \\
        -R $fasta \\
        -L ${interval_shard} \\
        --bqsr-recal-file ${recal_table} \\
        ${args} \\
        -O ${prefix}.${shard}.bqsr.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """
}
