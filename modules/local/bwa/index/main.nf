process BWA_INDEX {
    label 'process_high'

    // One-time index build: cached outside work/, keyed on the reference fasta.
    // Clear params.ref_cache_dir manually to force a rebuild.
    storeDir "${params.ref_cache_dir}/bwa_index"

    conda "bioconda::bwa=0.7.15"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bwa:0.7.15--0' :
        'community.wave.seqera.io/library/bwa:0.7.15--a41b4d78a6060742' }"


    input:
    path fasta  // Removido o tuple val(meta)

    output:
    path "*"             , emit: index // Removido o tuple
    path "versions.yml"  , emit: versions

    script:
    """
    bwa index ${fasta}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa: \$(echo \$(bwa 2>&1) | sed 's/^.*Version: //; s/Contact:.*\$//')
    END_VERSIONS
    """
}
