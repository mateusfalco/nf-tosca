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
    N_IN=\$(wc -l < ${bed_file})
    awk -F'\\t' '\$1 ~ /^chr([1-9]|1[0-9]|2[0-2]|[XYM])\$/' ${bed_file} > ${bed_file.baseName}.canonical.bed
    N_OUT=\$(wc -l < ${bed_file.baseName}.canonical.bed)
    echo ">>> target BED: \${N_IN} -> \${N_OUT} lines kept (chr1-22/X/Y/M only; non-matching chrom names, e.g. a BED using '1' instead of 'chr1', are dropped here)" >&2
    [ "\$N_OUT" -ge 1 ] || { echo "FATAL: target BED sanitization kept 0 of \${N_IN} lines -- check the chromosome naming convention in ${bed_file} (expected chr1..chrM, not 1..MT)" >&2; exit 1; }

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        awk: \$(awk -W version 2>&1 | head -n 1 | awk '{print \$2}' || awk --version 2>&1 | head -n 1 | awk '{print \$3}')
    END_VERSIONS
    """
}
