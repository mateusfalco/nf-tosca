process BIOBAMBAM2_BAMTOFASTQ {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::biobambam=2.0.87"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://community.wave.seqera.io/library/biobambam:2.0.87--82a987807be49765' :
        'community.wave.seqera.io/library/biobambam:2.0.87--82a987807be49765' }"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("*_{1,2}.fastq.gz"), emit: fastq
    path "versions.yml"                      , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    
    """
    bamtofastq \\
        filename=${bam} \\
        F=${prefix}_1.fastq.gz \\
        F2=${prefix}_2.fastq.gz \\
        gz=1 \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        biobambam2: \$(bamtofastq --help 2>&1 | grep "Version" | awk '{print \$2}')
    END_VERSIONS
    """
}
