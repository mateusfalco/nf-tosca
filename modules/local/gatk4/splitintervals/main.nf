process GATK_SPLITINTERVALS {
    tag "$label"
    label 'process_low'

    conda "bioconda::gatk4=4.2.4.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gatk4:4.2.4.1--ea4f015c593d8235' :
        'community.wave.seqera.io/library/gatk4:4.2.4.1--ea4f015c593d8235' }"

    input:
    val   label
    path  fasta
    path  fai
    path  dict
    path  target_bed // path(bed) or [] to scatter the whole genome
    val   scatter_count

    output:
    path "intervals_out/*.interval_list", emit: intervals
    path "versions.yml"                 , emit: versions

    script:
    def args          = task.ext.args ?: ''
    def has_bed       = target_bed && target_bed.name != '[]' && target_bed.name != 'NO_FILE'
    def intervals_cmd = has_bed ? "-L ${target_bed}" : ""
    def min_shard_mb  = params.scatter_min_shard_mb ?: 10

    """
    # Clamp --scatter-count to the region size: don't split a small capture
    # BED into more shards than it has ~${min_shard_mb} Mb chunks of work
    # (each shard otherwise pays GATK/JVM startup for seconds of real work).
    N=${scatter_count}
    if [ -n "${intervals_cmd}" ]; then
        SPAN_MB=\$(awk 'BEGIN{s=0} /^#|^track|^browser/{next} NF>=3{s+=\$3-\$2} END{printf "%d", (s/1000000)+0.5}' ${target_bed})
        BY_REGION=\$(( SPAN_MB / ${min_shard_mb} )); [ "\$BY_REGION" -lt 1 ] && BY_REGION=1
        [ "\$BY_REGION" -lt "\$N" ] && N=\$BY_REGION
        echo ">>> [${label}] BED span ~\${SPAN_MB} Mb -> --scatter-count \$N (was ${scatter_count})" >&2
    fi

    gatk SplitIntervals \\
        -R ${fasta} \\
        ${intervals_cmd} \\
        --scatter-count \$N \\
        ${args} \\
        -O intervals_out

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """
}
