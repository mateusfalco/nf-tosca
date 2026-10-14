process GATK_LEARNREADORIENTATIONMODEL {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::gatk4=4.2.4.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gatk4:4.2.4.1--ea4f015c593d8235' :
        'community.wave.seqera.io/library/gatk4:4.2.4.1--ea4f015c593d8235' }"

    input:
    tuple val(meta), path(f1r2_shards)

    output:
    tuple val(meta), path("*.read-orientation-model.tar.gz"), emit: artifact_prior
    path "versions.yml"                                     , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072
    // Mutect2 now runs per interval shard, so f1r2_shards is one file per
    // shard for this sample; LearnReadOrientationModel natively accepts
    // multiple -I inputs, no separate merge step needed.
    def input_cmd = f1r2_shards.collect { "-I ${it}" }.join(' ')

    """
    gatk --java-options "-Xmx${avail_mem}M" LearnReadOrientationModel \\
        ${input_cmd} \\
        -O ${prefix}.read-orientation-model.tar.gz \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """
}
