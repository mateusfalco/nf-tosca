// modules/local/picard/markduplicates/main.nf

process PICARD_MARKDUPLICATES {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::picard=2.26.10"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/picard:2.26.10--hdfd78af_0' :
        'community.wave.seqera.io/library/picard:2.26.10--364f59667fb1d011' }"

    input:
    tuple val(meta), path(bam) // Removido o path(bai) daqui, não é necessário

    output:
    tuple val(meta), path("*.md.bam"), path("*.bai"), emit: bam
    tuple val(meta), path("*.metrics.txt")          , emit: metrics
    path "versions.yml"                             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    
    // Alocação dinâmica de Java Heap (80% da memória disponível no label)
    def avail_mem = 3072
    if (!task.memory) {
        log.info '[Picard MarkDuplicates] Available memory not known - defaulting to 3GB.'
    } else {
        avail_mem = (task.memory.mega * 0.8).intValue()
    }

    """
    export _JAVA_OPTIONS="-Xmx${avail_mem}M"
    
    picard MarkDuplicates \\
        -I $bam \\
        -O ${prefix}.md.bam \\
        -M ${prefix}.md.metrics.txt \\
        --CREATE_INDEX true \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        picard: \$(picard MarkDuplicates --version 2>&1 | sed 's/.*Version: //')
    END_VERSIONS
    """
}
