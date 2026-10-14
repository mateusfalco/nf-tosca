process GATK_BASERECALIBRATOR {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::gatk4=4.2.4.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gatk4:4.2.4.1--ea4f015c593d8235' :
        'community.wave.seqera.io/library/gatk4:4.2.4.1--ea4f015c593d8235' }"

    input:
    tuple val(meta), path(bam), path(bai), path(interval_shard)
    path fasta
    path fai
    path dict
    path known_sites
    path known_sites_idx
    path mills_known_sites
    path mills_known_sites_idx

    output:
    tuple val(meta), path("*.recal_data.table"), emit: table
    path "versions.yml"                        , emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Shard-unique filename: multiple shards for the same sample must not
    // collide when staged together for GATK_GATHERBQSRREPORTS.
    def shard  = interval_shard.baseName

    def avail_mem = 3072
    if (!task.memory) {
        log.info '[GATK BaseRecalibrator] Available memory not known - defaulting to 3GB.'
    } else {
        avail_mem = (task.memory.mega * 0.8).intValue()
    }

    // calling_mode: 'tosca_improved' adds the Mills/1000G gold-standard indels
    // as a second known-sites file (GATK BQSR best practice). 'strict_gdc'
    // uses dbSNP only, as GDC's DNA-Seq pipeline does
    // (docs/gdc-reproducibility.md 4a). The Mills file is still staged either
    // way; this only controls whether it is passed to BaseRecalibrator.
    def mills_cmd = params.calling_mode == 'strict_gdc' ? '' : "--known-sites ${mills_known_sites}"

    """
    gatk --java-options "-Xmx${avail_mem}M" BaseRecalibrator \\
        -I $bam \\
        -R $fasta \\
        --known-sites $known_sites \\
        ${mills_cmd} \\
        -L ${interval_shard} \\
        ${args} \\
        -O ${prefix}.${shard}.recal_data.table

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """
}
