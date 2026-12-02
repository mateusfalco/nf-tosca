process BWA_MEM_SORT {
    tag "$meta.id"
    label 'process_high'

    // bwa mem | samtools sort share one process (pipe -- no intermediate SAM
    // on disk), and no upstream image carries both at these GDC-parity
    // versions. Purpose-built and published like tosca-fetch:
    //   ghcr.io/mateusfalco/tosca-bwa-samtools:0.7.15-1.9  (public, anon-pull)
    //   -- build recipe: containers/bwa-samtools/Dockerfile
    // (Replaces a Wave-built image: Wave assigns a new per-launch tag to any
    // process built from a bare `conda` directive with no explicit
    // container, which silently breaks -resume across launches.)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://ghcr.io/mateusfalco/tosca-bwa-samtools:0.7.15-1.9' :
        'ghcr.io/mateusfalco/tosca-bwa-samtools:0.7.15-1.9' }"
    conda "bioconda::bwa=0.7.15 bioconda::samtools=1.9"

    input:
    tuple val(meta), path(reads1), path(reads2)
    tuple val(meta2), path(index)
    tuple val(meta3), path(fasta)

    output:
    tuple val(meta), path("*.bam"), path("*.bam.bai"), emit: bam_bai
    path  "versions.yml"                              , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    // One task per samplesheet row. For a MULTI-lane sample the output BAM
    // and the RG ID must be lane-unique (otherwise the per-shard BQSR tables
    // collide at GATK_GATHERBQSRREPORTS and the publishDir clobbers). For the
    // single-lane case keep the exact old prefix + RG so existing runs stay
    // byte-identical.
    def multilane  = (meta.n_lane ?: 1) > 1
    def prefix     = task.ext.prefix ?: (multilane ? "${meta.id}.${meta.lane}" : "${meta.id}")
    def read_group = meta.read_group ? "-R ${meta.read_group}"
                   : (multilane
                        ? "-R \"@RG\\tID:${meta.id}.${meta.lane}\\tSM:${meta.id}\\tLB:${meta.id}\\tPU:${meta.lane}\\tPL:ILLUMINA\""
                        : "-R \"@RG\\tID:${meta.id}\\tSM:${meta.id}\\tPL:ILLUMINA\"")

    // bwa mem and samtools sort run concurrently in the same pipe, so split
    // BOTH cpus and memory between them instead of giving each the task's
    // full budget (which would oversubscribe the allocation). Indexing runs
    // after the pipe closes, once bwa is no longer competing for cores, so
    // it gets the task's full cpu budget.
    // bwa mem is the actual bottleneck (measured 619% CPU of 1000%
    // allocated on a full WES run, vs. samtools sort's comparatively light
    // compression work), so give it the bulk of the cpus rather than an
    // even split -- sort gets ~25%, capped at 4 threads, bwa gets the rest.
    def total_cpus   = task.cpus as int
    def sort_threads = Math.max(1, Math.min(4, (total_cpus * 0.25) as int))
    def bwa_threads  = Math.max(1, total_cpus - sort_threads)

    def total_mem_mb = task.memory ? task.memory.mega : 4096
    def sort_mem_mb  = Math.max(512, ((total_mem_mb * 0.25) / sort_threads).intValue())

    """
    # bwa's index is several files sharing one prefix; recover that prefix.
    INDEX=`find -L ./ -name "*.bwt" | sed 's/\\.bwt\$//'`

    bwa mem \\
        $args \\
        $read_group \\
        -t ${bwa_threads} \\
        \$INDEX \\
        $reads1 \\
        $reads2 | \\
    samtools sort -@ ${sort_threads} -m ${sort_mem_mb}M -o ${prefix}.aligned.sorted.bam -

    samtools index -@ ${total_cpus} ${prefix}.aligned.sorted.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa: \$(echo \$(bwa 2>&1) | sed 's/^.*Version: //; s/Contact:.*\$//')
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """
}
