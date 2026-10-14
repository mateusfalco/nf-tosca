// modules/local/samtools/merge_lanes/main.nf
//
// Multi-lane samples only: merge the per-lane sorted BAMs from BWA_MEM_SORT
// into one BAM per sample BEFORE MarkDuplicates, so cross-lane duplicates
// are detected (GDC order: align per read-group -> merge -> markdup -> BQSR).
// Single-lane samples skip this entirely (routed around in preprocessing.nf).
//
// Inputs are already coordinate-sorted (BWA_MEM_SORT pipes through
// `samtools sort`); `samtools merge` keeps them sorted and preserves every
// lane's @RG line in the header.

process SAMTOOLS_MERGE_LANES {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::samtools=1.9"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.9--h10a08f8_12' :
        'community.wave.seqera.io/library/samtools:1.9--18a7ada3f74b8c95' }"

    input:
    tuple val(meta), path(lane_bams)

    output:
    tuple val(meta), path("*.laneMerged.bam"), emit: bam
    path "versions.yml"                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // no index: the only consumer is Picard MarkDuplicates, which reads
    // sequentially and takes no BAI.
    """
    samtools merge -@ ${task.cpus} -c -p -f ${prefix}.laneMerged.bam ${lane_bams}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """
}
