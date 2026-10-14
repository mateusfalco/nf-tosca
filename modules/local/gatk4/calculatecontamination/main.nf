// modules/local/gatk4/calculatecontamination/main.nf

process GATK_CALCULATECONTAMINATION {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::gatk4=4.2.4.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gatk4:4.2.4.1--ea4f015c593d8235' :
        'community.wave.seqera.io/library/gatk4:4.2.4.1--ea4f015c593d8235' }"

    input:
    tuple val(meta), path(pileups)

    output:
    tuple val(meta), path("*.contamination.table"), emit: contamination
    tuple val(meta), path("*.segments.table")     , emit: segmentation
    path "versions.yml"                           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072

    """
    gatk --java-options "-Xmx${avail_mem}M" CalculateContamination \
        -I ${pileups} \
        -O ${prefix}.contamination.table \
        -tumor-segmentation ${prefix}.segments.table \
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """
}
