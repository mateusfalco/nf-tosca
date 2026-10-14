process PREPARE_TARGET_BED {
    tag "Sanitize_BED"
    label 'process_low'
    
    conda "conda-forge::gawk=5.3.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://ghcr.io/mateusfalco/tosca-ref-tools:1' :
        'ghcr.io/mateusfalco/tosca-ref-tools:1' }"

    input:
    path bed_file

    output:
    path "*.canonical.bed", emit: bed
    path "versions.yml"   , emit: versions

    script:
    """
    echo "Sanitizing Target BED..."
    awk -F'\\t' '\$1 ~ /^chr([1-9]|1[0-9]|2[0-2]|[XYM])\$/' ${bed_file} > ${bed_file.baseName}.canonical.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        awk: \$(awk -W version 2>&1 | head -n 1 | awk '{print \$2}' || awk --version 2>&1 | head -n 1 | awk '{print \$3}')
    END_VERSIONS
    """
}
