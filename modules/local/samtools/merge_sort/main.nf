process SAMTOOLS_MERGE_SORT {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::samtools=1.9"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.9--h10a08f8_12' :
        'community.wave.seqera.io/library/samtools:1.9--18a7ada3f74b8c95' }"

    input:
    tuple val(meta), path(bam_shards)
    path fasta
    path fai

    output:
    tuple val(meta), path("*.cram"), path("*.crai"), emit: bam_bai
    path "versions.yml"                            , emit: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // samtools cat concatenates BAM records regardless of input order (no
    // positional/genomic-order requirement, unlike gatk GatherBamFiles), so
    // scattered ApplyBQSR shards can be gathered without tracking shard
    // order through the channel operations upstream.
    def total_mem_mb = task.memory ? task.memory.mega : 4096
    def sort_mem_mb  = Math.max(512, ((total_mem_mb * 0.5) / task.cpus).intValue())

    // Final published BAM only (not the transient BWA/MarkDuplicates
    // intermediates): CRAM's reference-based compression cuts storage
    // ~30-60% vs BAM for the same, lossless alignment content. Downstream
    // GATK tools (Mutect2, GetPileupSummaries) already take -R and read
    // CRAM natively.
    """
    samtools cat -o ${prefix}.merged.unsorted.bam ${bam_shards}

    samtools sort -@ ${task.cpus} -m ${sort_mem_mb}M --reference ${fasta} -O cram -o ${prefix}.bqsr.cram ${prefix}.merged.unsorted.bam
    rm ${prefix}.merged.unsorted.bam

    samtools index -@ ${task.cpus} ${prefix}.bqsr.cram

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """
}
