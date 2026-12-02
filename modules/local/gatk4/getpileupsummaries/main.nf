// modules/local/gatk4/getpileupsummaries/main.nf

process GATK_GETPILEUPSUMMARIES {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::gatk4=4.2.4.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gatk4:4.2.4.1--ea4f015c593d8235' :
        'community.wave.seqera.io/library/gatk4:4.2.4.1--ea4f015c593d8235' }"

    input:
    tuple val(meta), path(bam), path(bai)
    path fasta
    path fai
    path dict
    path variants_for_contamination
    path variants_idx
    path target_bed

    output:
    tuple val(meta), path("*.pileups.table"), emit: pileup
    path "versions.yml"                     , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072
    
    // Supports both an empty-list value channel and the nf-core NO_FILE convention
    def intervals_cmd = target_bed && target_bed.name != '[]' && target_bed.name != 'NO_FILE' ? "-L ${target_bed}" : ""

    """
    gatk --java-options "-Xmx${avail_mem}M" GetPileupSummaries \\
        -I ${bam} \\
        -R ${fasta} \\
        -V ${variants_for_contamination} \\
        -L ${variants_for_contamination} \\
        ${intervals_cmd} \\
        -O ${prefix}.pileups.table \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """
}
